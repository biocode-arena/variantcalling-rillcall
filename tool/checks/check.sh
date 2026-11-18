#!/usr/bin/env bash
set -euo pipefail
tag=$1
shift
checks=$(cd -- "$(dirname -- "$0")" && pwd)
for sample in "$@"; do
    input="trials/$sample.bam"
    if [[ $sample == full ]]; then input=../dev/mini/reads.bam; fi
    echo "$sample"
    /usr/bin/time -f '%e s %M KiB' "$checks/../run.sh" "$input" ../dev/mini/ref.fa "trials/$tag-$sample.vcf" 8
    python3 "$checks/devcheck.py" ../dev/mini "trials/$tag-$sample.vcf" --scorer ../score.py --errors "trials/$tag-$sample.errors"
done
