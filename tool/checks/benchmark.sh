#!/usr/bin/env bash
set -euo pipefail
: > trials/timing.tsv
for rep in 1 2 3 4 5; do
    for t in 1 8; do
        /usr/bin/time -a -o trials/timing.tsv -f "mini $t $rep %e %U %S %M" \
            variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa "trials/timed-mini-$t.vcf" "$t"
    done
done
for rep in 1 2 3; do
    for t in 1 8; do
        /usr/bin/time -a -o trials/timing.tsv -f "load12 $t $rep %e %U %S %M" \
            variantcaller/run.sh trials/load12/reads.bam trials/load12/ref.fa "trials/timed-load12-$t.vcf" "$t"
    done
    /usr/bin/time -a -o trials/timing.tsv -f "keep-pages 8 $rep %e %U %S %M" \
        trials/keep-pages trials/load12/reads.bam trials/load12/ref.fa trials/keep-pages.vcf 8
done
cmp trials/timed-load12-1.vcf trials/timed-load12-8.vcf
cmp trials/timed-load12-8.vcf trials/keep-pages.vcf
cmp trials/timed-mini-8.vcf trials/final-full.vcf
cmp trials/timed-mini-1.vcf trials/timed-mini-8.vcf
