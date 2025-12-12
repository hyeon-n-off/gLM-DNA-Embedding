import argparse
import pysam
import pandas as pd

def main():
    ap = argparse.ArgumentParser(description="Prepare ClinVar SNV dataset for contrastive training")
    
    ap.add_argument("--vcf", default="clinvar.vcf", help="Path to .vcf file")
    ap.add_argument("--fasta", default="hg38.fa", help="Path to .fa file")
    ap.add_argument("--out", default="clinvar_compact.csv", help="Output CSV path")
    ap.add_argument("--window", type=int, default=1024, help="Window length (default: 1024)")
    args = ap.parse_args()
    
    if args.window % 2 != 0:
        raise ValueError("Window length must be even; 1024 recommended.")
    
    half = args.window // 2
    mut_idx = half - 1

    fa = pysam.FastaFile(args.fasta)
    vcf = pysam.VariantFile(args.vcf)

    out_df = pd.DataFrame(columns=["ref_seq", "mut_index", "alt", "label"])
    out_df.to_csv(args.out, index=False)

    count = 0
    for rec in vcf:
        chrom = "chr" + str(rec.chrom)
        pos = rec.pos

        # ref is character or string
        ref = rec.ref.upper()
        # alts is tuple
        alts = rec.alts or ()

        if not rec.info.get("CLNSIG", None):
            continue

        # we need only SNV
        if rec.info.get("CLNVC", None) != "single_nucleotide_variant":
            continue
        
        # Do not use "no_assertion_criteria_provided" or "_conflicting_classifications" with low reliability.
        if "CLNREVSTAT" not in rec.info or \
            "no_assertion_criteria_provided" in rec.info["CLNREVSTAT"] or \
            "_conflicting_classifications" in rec.info["CLNREVSTAT"]:
            continue
        
        # CLNSIG is tuple
        cl = rec.info["CLNSIG"][0]

        for alt in alts:
            alt = (alt or "").upper()

            if alt == ref:
                print(f"Warning: alt == ref for {chrom}:{pos} {ref}>{alt}")
                continue
            
            # Build window [pos-511, pos+511]
            start = pos - (half - 1)
            end = pos + half

            # Boundaries check
            if start < 1:
                print(f"Warning: start {start} < 1 for {chrom}:{pos}")
                continue
            
            # fetch uses 0-based
            try:
                seq = fa.fetch(chrom, start - 1, end)
            except:
                print(f"Warning: could not fetch {chrom}:{start}-{end}")
                continue

            if len(seq) != args.window:
                print(f"Warning: fetched sequence length {len(seq)} != window {args.window} for {chrom}:{start}-{end}")
                continue

            seq = seq.upper()

            if seq[mut_idx] != ref:
                continue

            if "Pathogenic" in cl or "Likely_pathogenic" in cl:
                label = -1
            elif "Benign" in cl:
                label = 1
            else:
                # Remove: Uncertain, Likely Benign, Conflicting, Not Provided, Other
                continue
            
            # mode = append
            pd.DataFrame([{
                "ref_seq": seq,
                "mut_index": mut_idx,
                "alt": alt,
                "label": label
            }]).to_csv(args.out, mode="a", header=False, index=False)
            count += 1
    
    print(f"Wrote {count} SNVs to {args.out}")

if __name__ == "__main__":
    main()
