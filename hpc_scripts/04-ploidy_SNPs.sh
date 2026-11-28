#!/usr/bin/env bash
#SBATCH --export=NONE
#SBATCH --nodes=1 --ntasks-per-node=12
#SBATCH --partition=uri-cpu
#SBATCH --no-requeue
#SBATCH --mem=50GB
#SBATCH -t 120:00:00
#SBATCH -o output/SNP_ploidy/"%x_output.%j"
#SBATCH -e output/SNP_ploidy/"%x_error.%j"

## Load Conda environment with biscuit downloaded 
module load conda/latest
conda activate /work/pi_hputnam_uri_edu/conda/envs/biscuit

## Set paths
biscuit_path="/work/pi_hputnam_uri_edu/conda/envs/biscuit/bin"
input="/scratch3/workspace/emma_strand_uri_edu-shared/HoloInt_all_deduplicated/biscuit"
out="/scratch3/workspace/emma_strand_uri_edu-shared/HoloInt_all_deduplicated/biscuit/filtered_vcfs"

## 1. Focus on CT/GA SNPs only
bcftools view -i '((REF="C" & ALT="T") | (REF="G" & ALT="A"))' ${out}/merged.filtered.vcf.gz -Oz -o ${out}/ct_snps.vcf.gz
bcftools index ${out}/ct_snps.vcf.gz

## 2. Split merged SNPs by group
bcftools view -S ${out}/triploid_samples.txt ${out}/ct_snps.vcf.gz -Oz -o ${out}/triploid.vcf.gz
bcftools view -S ${out}/diploid_samples.txt ${out}/ct_snps.vcf.gz -Oz -o ${out}/diploid.vcf.gz

## 3. Generate genotype tables
bcftools query -f '%CHROM\t%POS[\t%GT]\n' ${out}/triploid.vcf.gz > ${out}/triploid_genotypes.tsv
bcftools query -f '%CHROM\t%POS[\t%GT]\n' ${out}/diploid.vcf.gz > ${out}/diploid_genotypes.tsv

# 4. Python analysis: find SNPs ≥90% triploids and ≤10% diploids, vice versa, and ≥70% overall
python <<'EOF'
import pandas as pd

out = "/scratch3/workspace/emma_strand_uri_edu-shared/HoloInt_all_deduplicated/biscuit/filtered_vcfs"
trip = pd.read_csv(f"{out}/triploid_genotypes.tsv", sep="\t", header=None)
dip = pd.read_csv(f"{out}/diploid_genotypes.tsv", sep="\t", header=None)

def is_variant(gt):
    return gt not in ["0/0", "./."]

trip["trip_count"] = trip.iloc[:, 2:].apply(lambda r: sum(is_variant(x) for x in r), axis=1)
dip["dip_count"] = dip.iloc[:, 2:].apply(lambda r: sum(is_variant(x) for x in r), axis=1)

trip_frac = trip["trip_count"] / (trip.shape[1] - 2)
dip_frac = dip["dip_count"] / (dip.shape[1] - 2)

# Triploid-specific: ≥80% triploid, ≤20% diploid
trip_specific = trip[(trip_frac >= 0.8) & (dip_frac <= 0.2)]
trip_specific[[0, 1]].to_csv(f"{out}/triploid_specific_ct_snps.txt", sep="\t", index=False, header=False)

# Diploid-specific: ≥80% diploid, ≤20% triploid
dip_specific = trip[(dip_frac >= 0.8) & (trip_frac <= 0.2)]
dip_specific[[0, 1]].to_csv(f"{out}/diploid_specific_ct_snps.txt", sep="\t", index=False, header=False)

# Combine all samples and find SNPs in ≥10% of total
merged = pd.concat([trip, dip], axis=1)
merged = merged.loc[:, ~merged.columns.duplicated()]  # remove duplicate CHROM/POS
all_gt = pd.concat([trip.iloc[:, 2:-2], dip.iloc[:, 2:-2]], axis=1)
merged["all_count"] = all_gt.apply(lambda r: sum(is_variant(x) for x in r), axis=1)
all_frac = merged["all_count"] / all_gt.shape[1]

common = merged[all_frac >= 0.1]
common[[0, 1]].to_csv(f"{out}/common_10pct_ct_snps.txt", sep="\t", index=False, header=False)
EOF

bcftools query -f '%CHROM\t%POS\n' ${out}/ct_snps.10p.vcf > ${out}/ct_snps.10p.locations.txt
bcftools query -f '%CHROM\t%POS\n' ${out}/ct_snps.vcf > ${out}/ct_snps.locations.txt