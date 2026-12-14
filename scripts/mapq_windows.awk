## Mapping quality per window from `samtools view` records.
## Usage: samtools view -F 0xF04 in.bam | awk -v w=<window> -v q=<min_mapq> -f mapq_windows.awk ref.fasta.fai -
## Reads are binned by their leftmost aligned position (SAM POS). Output, one row per window
## of every sequence in the .fai, in .fai order (BED-like, 0-based start, end capped at the
## sequence length, like the mosdepth windows): seqname, start, end, n_reads, mean_mapq,
## frac_mapq0, frac_mapq_ge<q>. Windows without reads get n_reads 0 and NA.
BEGIN { FS = "\t"; OFS = "\t" }
NR == FNR { len[$1] = $2; order[++nseq] = $1; next }
{
    k = $3 SUBSEP int(($4 - 1) / w)
    n[k]++
    s[k] += $5
    if ($5 == 0) z[k]++
    if ($5 >= q) h[k]++
}
END {
    print "seqname", "start", "end", "n_reads", "mean_mapq", "frac_mapq0", "frac_mapq_ge" q
    for (i = 1; i <= nseq; i++) {
        c = order[i]
        nb = int((len[c] - 1) / w) + 1
        for (b = 0; b < nb; b++) {
            k = c SUBSEP b
            st = b * w
            en = (b + 1) * w
            if (en > len[c]) en = len[c]
            if (k in n)
                printf "%s\t%d\t%d\t%d\t%.3f\t%.5f\t%.5f\n", c, st, en, n[k], s[k] / n[k], z[k] / n[k], h[k] / n[k]
            else
                printf "%s\t%d\t%d\t0\tNA\tNA\tNA\n", c, st, en
        }
    }
}
