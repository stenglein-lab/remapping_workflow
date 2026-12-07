/*
  Call low-frequency variants using lofreq
 */ 

workflow CALL_LOW_FREQUENCY_VARIANTS {

 take:
  bam_fasta       // [meta, bam, fasta_rec, fasta, fai, bai]

 main:

  APPLY_BSQR(bam_fasta)

  CALL_SNVS(APPLY_BSQR.out.bam_fasta)

 emit:
  vcf           = CALL_SNVS.out.vcf
  bam_fasta_vcf = CALL_SNVS.out.bam_fasta_vcf

}


/*
 This process performs gatk "Base Quality Score Recalibration" (BQSR).
 BQSR is "a data pre-processing step that detects systematic errors made by 
 the sequencing machine when it estimates the accuracy of each base call."
 see: 
 https://gatk.broadinstitute.org/hc/en-us/articles/360035890531-Base-Quality-Score-Recalibration-BQSR-

 The use of this tool is recommended for downstream variant calling using lofreq
 see: https://csb5.github.io/lofreq/commands/
*/
process APPLY_BSQR {
  tag "${meta.id}"
  label 'process_medium'

  container "${workflow.containerEngine in ['singularity', 'apptainer'] 
    ? 'https://depot.galaxyproject.org/singularity/gatk4-spark:4.7.0.0--h9ee0642_0'
    : 'biocontainers/gatk4-spark:4.7.0.0--h9ee0642_0'}"

  input:
  tuple val(meta), path(bam), val(fasta_rec), path(fasta), path(fai), path(bai) 

  output:
  tuple val(meta), path("*.bsqr.bam"), path(fasta), path(fai), path(bai), emit: bam_fasta

  script:
  """
  # TODO: allow setting up of bed files for ignoring regions 
  touch empty.bed 
  gatk IndexFeatureFile -I empty.bed

  gatk CreateSequenceDictionary -R ${fasta}

  gatk BaseRecalibrator \
     -I ${bam} \
     -R ${fasta} \
     --known-sites empty.bed \
     -O recalibration.table

  gatk ApplyBQSR \
     -I ${bam} \
     -R ${fasta} \
     --bqsr-recal-file recalibration.table \
     -O ${bam.baseName}.bsqr.bam
  """
}

/*
 Call SNVs using lofreq
*/
process CALL_SNVS {
  tag "${meta.id}"
  label 'process_low'

  container "${workflow.containerEngine in ['singularity', 'apptainer'] 
    ? 'https://depot.galaxyproject.org/singularity/lofreq:2.1.5--py39h9f2253c_15'
    : 'biocontainers/lofreq:2.1.5--py39h9f2253c_15'}"

  input:
  tuple val(meta), path(bam), path(fasta), path(fai), path(bai) 

  output:
  tuple val(meta), path("*.vcf.gz"), emit: vcf 
  tuple val(meta), path(bam), path(fasta), path("*.vcf.gz"), emit: bam_fasta_vcf 

  script:
  def vcf_base_name = bam.name - '.bsqr.bam'

  """
  # create indices
  lofreq faidx ${fasta}
  lofreq index ${bam}

  # lofreq call to quantify variant frequencies 
  # uvcf refers to unfiltered vcf
  lofreq call \
   --no-default-filter \
   -f ${fasta} \
   -o ${vcf_base_name}.uvcf.gz \
   ${bam}

  # call lofreq filter separately to avoid doing strand-bias filtering
  # -v N --> requires minimum Nx coverage (e.g. 40 = call variants at positions with > 40x coverage)
  # -V 0 --> no coverage maximum                                                
  # -a N --> call variants above fraction N (e.g. 0.03 = call variants with >3% allele freq)
  # -A 0 --> no maximum allele frequency 
  lofreq filter \
    -v ${params.min_depth_for_variant_call} \
    -V 0 \
    -a ${params.min_allele_freq} \
    -A 0 \
    --no-defaults \
    -i ${vcf_base_name}.uvcf.gz \
    -o ${vcf_base_name}.vcf.gz

  # TODO: could make it an option to retain this file
  rm ${vcf_base_name}.uvcf.gz
  """
}

