process GENERATE {
  memory { (acc == "RF00005" ? 20.GB : 2560.MB) * task.attempt }
  tag "${acc}"
  maxForks 30
  // 130-145 = killed (OOM/time limit): retry with more memory, otherwise stop as before
  errorStrategy { task.exitStatus in (130..145) && task.attempt <= 2 ? 'retry' : 'finish' }
  maxRetries 2
  publishDir "${params.release}/seed_tree", mode: "copy"

  input:
  val(acc)

  output:
  path("${acc}.seed_tree")

  script:
  """
  writeAnnotatedTree.pl '${acc}'
  mv '${acc}'.taxtree '${acc}'.seed_tree
  """
}

workflow GENERATE_TREE {
  take:
  families
  emit:
  seed_trees
  main:
  families | GENERATE | set { seed_trees }
}
