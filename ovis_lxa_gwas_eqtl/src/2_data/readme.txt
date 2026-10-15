# Save relevant columns from jsonl stringent
jq -r '[.CHROM, .POS, .REF, .ALT, .FILTER, .AF[0],
        (.CSQ[0] | .Consequence, .IMPACT, .SYMBOL, .VARIANT_CLASS),
        .Phen_score] | @tsv' \
    phen_score_tail_variants_pm08.jsonl > phen_score_tail_variants_pm08.tsv

# Save relevant columns from jsonl conservative
jq -r '[.CHROM, .POS, .REF, .ALT, .FILTER, .AF[0],
        (.CSQ[0] | .Consequence, .IMPACT, .SYMBOL, .VARIANT_CLASS),
        .Phen_score] | @tsv' \
    phen_score_tail_variants_pm05.jsonl > phen_score_tail_variants_pm05.tsv

# Check phen_score distribution on any JSONL (last field = Phen_score)
jq -r '.Phen_score' phen_score_tail_variants_pm08.jsonl | awk '$1>0{pos++} $1<=0{neg++} $1>0.8{hi++} $1<-0.8{lo++} END{print "positive: "pos"\nnegative: "neg"\nscore > 0.8: "hi"\nscore < -0.8: "lo}'


# Check phen_score distribution on any TSV (col 11 = Phen_score after header)
awk -F'\t' 'NR>1{print $11}' phen_score_tail_variants_pm08.tsv | awk '$1>0.8{hi++} $1<-0.8{lo++} $1>0.5&&$1<=0.8{himod++} $1>=-0.8&&$1<-0.5{lomod++} END{print "score > 0.8: "hi"\n0.5 < score <= 0.8: "himod"\n-0.8 <= score < -0.5: "lomod"\nscore < -0.8: "lo}'

