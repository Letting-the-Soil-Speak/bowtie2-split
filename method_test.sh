#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 4 ]]; then
  echo "Usage: $0 <split_script.py> <align_script.py> <ref.fa> <r1.fq> [r2.fq|None] [chunk_size_mb] [ramdisk_dir] [seed] [threads] [work_dir] [extra_bowtie2_args...]"
  exit 1
fi

SPLIT_PY="$1"
ALIGN_PY="$2"
REF_FA="$3"
R1_FQ="$4"
R2_FQ="${5:-None}"
CHUNK_MB="${6:-0.1}"
RAMDISK="${7:-/dev/shm/bt2_test_ramdisk}"
SEED="${8:-42}"
THREADS="${9:-8}"
WORK_DIR="${10:-/tmp/bt2_bash_test}"
shift $(( $# >= 10 ? 10 : $# ))
EXTRA_BT2_ARGS=("$@")

for cmd in python3 bash bowtie2 bowtie2-build samtools; do
  command -v "$cmd" >/dev/null 2>&1 || { echo "Missing required command: $cmd"; exit 1; }
done

mkdir -p "$WORK_DIR" "$RAMDISK"
MONO_IDX_DIR="$WORK_DIR/mono_index"
CHUNK_FA_DIR="$WORK_DIR/split_fasta"
CHUNK_IDX_DIR="$WORK_DIR/chunk_indexes"
MONO_ALIGN_DIR="$WORK_DIR/mono_align"
CHUNK_ALIGN_DIR="$WORK_DIR/chunk_align"
mkdir -p "$MONO_IDX_DIR" "$CHUNK_FA_DIR" "$CHUNK_IDX_DIR" "$MONO_ALIGN_DIR" "$CHUNK_ALIGN_DIR"

# ---------------------------------------------------------------------------
# 1. Monolithic index + alignment (deterministic via --seed)
# ---------------------------------------------------------------------------
MONO_PREFIX="$MONO_IDX_DIR/full_db"
bowtie2-build --threads "$THREADS" --seed "$SEED" "$REF_FA" "$MONO_PREFIX"

MONO_SAM="$MONO_ALIGN_DIR/mono.sam"
MONO_BAM="$MONO_ALIGN_DIR/mono.sorted.bam"

if [[ "$R2_FQ" == "None" ]]; then
  bowtie2 -x "$MONO_PREFIX" -S "$MONO_SAM" --threads "$THREADS" --seed "$SEED" \
    --interleaved "$R1_FQ" "${EXTRA_BT2_ARGS[@]}"
else
  bowtie2 -x "$MONO_PREFIX" -S "$MONO_SAM" --threads "$THREADS" --seed "$SEED" \
    -1 "$R1_FQ" -2 "$R2_FQ" "${EXTRA_BT2_ARGS[@]}"
fi

samtools view -bS "$MONO_SAM" | samtools sort -@ "$THREADS" -o "$MONO_BAM"
samtools index "$MONO_BAM"

# ---------------------------------------------------------------------------
# 2. Split FASTA using your split script
# ---------------------------------------------------------------------------
SPLIT_PREFIX="$CHUNK_FA_DIR/chunk"
python3 - "$SPLIT_PY" "$REF_FA" "$SPLIT_PREFIX" "$CHUNK_MB" <<'PY'
import glob
import runpy
import sys

script_path, fasta_in, out_prefix, size_mb = sys.argv[1:5]
sys.argv = [script_path, "-i", fasta_in, "-o", out_prefix, "-s", size_mb]
ns = runpy.run_path(script_path, run_name="__main__")

# Retry with float target_size_mb if the script failed due to str multiplication
if "split_fasta_by_size" in ns and not glob.glob(f"{out_prefix}_part*.fasta"):
    ns["split_fasta_by_size"](fasta_in, out_prefix, float(size_mb))
PY

shopt -s nullglob
CHUNK_FASTAS=("${SPLIT_PREFIX}"_part*.fasta)
shopt -u nullglob

if [[ ${#CHUNK_FASTAS[@]} -eq 0 ]]; then
  echo "ERROR: No chunk FASTA files were produced at ${SPLIT_PREFIX}_part*.fasta"
  exit 1
fi

# ---------------------------------------------------------------------------
# 3. Build chunk indexes directly inside this wrapper
# ---------------------------------------------------------------------------
idx_num=0
for chunk_fa in "${CHUNK_FASTAS[@]}"; do
  idx_num=$((idx_num + 1))
  chunk_tag=$(printf "chunk_%03d" "$idx_num")
  chunk_sub_dir="$CHUNK_IDX_DIR/$chunk_tag"
  mkdir -p "$chunk_sub_dir"
  bowtie2-build --threads "$THREADS" --seed "$SEED" "$chunk_fa" "$chunk_sub_dir/$chunk_tag"
done

# ---------------------------------------------------------------------------
# 4. Run your alignment script with --seed injected into bowtie2
# ---------------------------------------------------------------------------
PATCHED_ALIGN_PY="$WORK_DIR/run_align_patched.py"
python3 - "$ALIGN_PY" "$PATCHED_ALIGN_PY" "$SEED" <<'PY'
import sys

src_py, dst_py, seed = sys.argv[1:4]
code = open(src_py, encoding="utf-8").read()

code = code.replace(
    'command = f"bowtie2 -x {database} -S {sample_output_file} --threads 4',
    f'command = f"bowtie2 -x {{database}} -S {{sample_output_file}} --threads 4 --seed {seed}'
)
code = code.replace(
    'command = f"bowtie2 -x {database} -S {sample_output_file} --threads 4 {bowtie_args} --interleaved',
    f'command = f"bowtie2 -x {{database}} -S {{sample_output_file}} --threads 4 --seed {seed} {{bowtie_args}} --interleaved'
)
code = code.replace("int(num_workers / 4)", "max(1, num_workers // 4)")

open(dst_py, "w", encoding="utf-8").write(code)
PY

python3 "$PATCHED_ALIGN_PY" \
  --input_pair "${R1_FQ},${R2_FQ}" \
  -x "$CHUNK_IDX_DIR" \
  --ramdisk "$RAMDISK" \
  --threads "$THREADS" \
  -S "$CHUNK_ALIGN_DIR" \
  "${EXTRA_BT2_ARGS[@]}"

MERGED_BAM=$(find "$CHUNK_ALIGN_DIR" -maxdepth 2 -name "*.bam" ! -name "*.sort.bam" | head -n 1)
if [[ -z "${MERGED_BAM:-}" || ! -f "$MERGED_BAM" ]]; then
  echo "ERROR: Could not locate merged BAM inside $CHUNK_ALIGN_DIR"
  exit 1
fi

MERGED_SORTED="$WORK_DIR/chunked_merged.sorted.bam"
samtools sort -@ "$THREADS" -o "$MERGED_SORTED" "$MERGED_BAM"

# ---------------------------------------------------------------------------
# 5. Compare monolithic BAM vs. merged chunked BAM
# ---------------------------------------------------------------------------
python3 - "$MONO_BAM" "$MERGED_SORTED" <<'PY'
import subprocess
import sys
from collections import defaultdict

mono_bam, chunk_bam = sys.argv[1:3]

def load_reads(bam):
    out = subprocess.check_output(["samtools", "view", bam], text=True)
    reads = defaultdict(list)
    for line in out.splitlines():
        if not line:
            continue
        f = line.split("\t")
        flag = int(f[1])
        if flag & 0x800:
            continue
        as_val = None
        for tag in f[11:]:
            if tag.startswith("AS:i:"):
                as_val = int(tag.split(":", 2)[2])
                break
        reads[f[0]].append({
            "mapped": not bool(flag & 0x4),
            "rname": "*" if (flag & 0x4) else f[2],
            "mapq": int(f[4]),
            "as": as_val,
        })
    return reads

m = load_reads(mono_bam)
c = load_reads(chunk_bam)

m_mapped = {q for q, rs in m.items() if any(r["mapped"] for r in rs)}
c_mapped = {q for q, rs in c.items() if any(r["mapped"] for r in rs)}
both = m_mapped & c_mapped

same_ref = diff_ref = mapq_up = mapq_down = mapq_eq = 0
for q in both:
    mb = max((r for r in m[q] if r["mapped"]), key=lambda r: (r["as"] if r["as"] is not None else -10**9, r["mapq"]))
    cb = max((r for r in c[q] if r["mapped"]), key=lambda r: (r["as"] if r["as"] is not None else -10**9, r["mapq"]))
    if mb["rname"] == cb["rname"]:
        same_ref += 1
    else:
        diff_ref += 1
    if cb["mapq"] > mb["mapq"]:
        mapq_up += 1
    elif cb["mapq"] < mb["mapq"]:
        mapq_down += 1
    else:
        mapq_eq += 1

multi_rec = sum(1 for rs in c.values() if len(rs) > 1)
multi_map = sum(1 for rs in c.values() if sum(1 for r in rs if r["mapped"]) > 1)

print("\n=== MONOLITHIC VS. CHUNKED SUMMARY ===")
print(f"Mapped (monolithic)       : {len(m_mapped)}")
print(f"Mapped (chunked merged)   : {len(c_mapped)}")
print(f"  Both mapped             : {len(both)}")
print(f"  Only monolithic mapped  : {len(m_mapped - c_mapped)}")
print(f"  Only chunked mapped     : {len(c_mapped - m_mapped)}")
print(f"Merged QNAMEs >1 record   : {multi_rec}")
print(f"Merged QNAMEs >1 mapped   : {multi_map}")
print(f"Shared mapped same RNAME  : {same_ref}")
print(f"Shared mapped diff RNAME  : {diff_ref}")
print(f"MAPQ merged > mono        : {mapq_up}")
print(f"MAPQ merged < mono        : {mapq_down}")
print(f"MAPQ merged == mono       : {mapq_eq}")
PY
