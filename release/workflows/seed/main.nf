process GENERATE_SEED_FILE {
  memory { (acc == "RF00005" ? 20.GB : 2560.MB) * task.attempt }
  tag "${acc}"
  maxForks 50
  // 130-145 = killed (OOM/time limit): retry with more memory, otherwise stop as before
  errorStrategy { task.exitStatus in (130..145) && task.attempt <= 2 ? 'retry' : 'finish' }
  maxRetries 2

  input:
  val(acc)

  output:
  tuple val(acc), path("${acc}.seed")

  script:
  """
  writeAnnotatedSeed.pl '${acc}'
  mv ${acc} ${acc}.seed
  """
}

process MERGE_SEEDS {
  publishDir "${params.release}", mode: "copy"

  input:
  //path("family*.seed")
  // keep original names (RFxxxxx.seed); a "*.seed" pattern renames them 1.seed, 2.seed, ...
  path(seeds)

  output:
  path("Rfam.seed.gz"), emit: seed_gz

  script:
  """
  #find . -name 'family*.seed' | xargs -I {} cat {} > Rfam.seed
  #find . -name '*.seed' | xargs -I {} cat {} > Rfam.seed
  # Exclude Rfam.seed from the find to prevent input=output error
  # sorted so Rfam.seed is in accession order
  find . -name '*.seed' -not -name 'Rfam.seed' | sort | xargs -I {} cat {} > Rfam.seed
  gzip Rfam.seed
  """
}

workflow GENERATE_SEED {
  take:
  families
  emit:
  seeds
  seed_gz
  main:
  families | GENERATE_SEED_FILE | set { seeds }
  seeds | map { it[1] } | collect | MERGE_SEEDS
  MERGE_SEEDS.out.seed_gz | set { seed_gz }
}
