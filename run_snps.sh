#Try and extract SNP genotypes for LBIO patients to test the Thermofisher plate
#Want LB038, LB042, LB084
#Data is here:  /directflow/SCCGGroupShare/projects/data/experimental_data/projects/LBIO/genotypes/EUR_LBIO_R2_0.4.dose.vcf.gz

#!/bin/bash

fpga
until qrsh -l mem_requested=8G -pe smp 4; do sleep 2; done
conda activate /home/jiafan/miniconda3/envs/Seuratv5

# Input table (SNP   chrom   position)
SNP_FILE="/directflow/SCCGGroupShare/projects/venchi/Lung/SNP_genotyping/data/snps.txt"

OUTDIR="/directflow/SCCGGroupShare/projects/venchi/Lung/SNP_genotyping/data"

SIF="/directflow/SCCGGroupShare/projects/software/sceqtl_pipelines.sif"
VCF="/directflow/SCCGGroupShare/projects/data/experimental_data/projects/LBIO/genotypes/EUR_LBIO_R2_0.4.dose.vcf.gz"

# Log file for missing SNPs
MISSING="${OUTDIR}/missing_snps.log"
echo -n "" > "$MISSING"

# Get list of valid chromosomes from VCF header
VALID_CONTIGS=$(singularity exec --bind /directflow/SCCGGroupShare/projects/ "$SIF" \
    bcftools view -h "$VCF" | grep "##contig" | sed -E 's/.*ID=([^,>]+).*/\1/')

# Get sample IDs from VCF
SAMPLE_IDS=$(singularity exec --bind /directflow/SCCGGroupShare/projects/ "$SIF" \
    bcftools query -l "$VCF" | tr '\n' '\t')

echo "Detected VCF contigs: $VALID_CONTIGS"
echo "Detected sample IDs: $SAMPLE_IDS"
echo ""

# Loop through each SNP
while read SNP CHR POS; do
    [[ -z "$SNP" ]] && continue

    # Clean input
    SNP=$(echo "$SNP" | tr -d '\r')
    CHR=$(echo "$CHR" | tr -d '\r')
    POS=$(echo "$POS" | tr -d '\r')

    # Check if chromosome exists
    if ! echo "$VALID_CONTIGS" | grep -wq "$CHR"; then
        echo "$SNP - Chromosome $CHR not in VCF" | tee -a "$MISSING"
        continue
    fi

    REGION="${CHR}:${POS}"
    OUTFILE="${OUTDIR}/${SNP}.txt"

    echo "Extracting $SNP → $REGION"

    # Write header (CHROM POS REF ALT sampleIDs) and append genotypes
    {
        echo -e "CHROM\tPOS\tREF\tALT\t$SAMPLE_IDS"
        singularity exec --bind /directflow/SCCGGroupShare/projects/ "$SIF" \
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' \
            -r "$REGION" "$VCF"
    } > "$OUTFILE"

done < "$SNP_FILE"