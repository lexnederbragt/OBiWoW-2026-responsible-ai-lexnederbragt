# Reference build plausibility check on chromosome 21

This is a heuristic check based on whether the reference base on chr21 matches one of the reported GWAS alleles.
It cannot prove the original build, but it can indicate which local reference fits better.

## CAS
- hg19: total_rows=9847, allele_pair_matches=9847, complement_pair_matches=1408, exact_effect_matches=2013, exact_other_matches=7834, either_pair_matches=9847
- hg38: total_rows=9847, allele_pair_matches=4519, complement_pair_matches=4459, exact_effect_matches=2340, exact_other_matches=2179, either_pair_matches=8335

## IHD
- hg19: total_rows=11483, allele_pair_matches=5199, complement_pair_matches=5170, exact_effect_matches=2688, exact_other_matches=2511, either_pair_matches=9619
- hg38: total_rows=11483, allele_pair_matches=11483, complement_pair_matches=1757, exact_effect_matches=0, exact_other_matches=11483, either_pair_matches=11483

