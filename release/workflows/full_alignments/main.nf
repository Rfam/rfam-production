process BUILD_ALIGNMENT {
  tag { "$acc" }
  maxForks 60 // Run this process only
  // rfmake.pl submits cmalign as its own SLURM job (--time=48:00:00) and waits
  // for it, so this task must outlive that job; memory is for rfmake itself
  // (fetching hit sequences, handling the alignment). Largest families by num_full.
  // Last attempt (exceptional case) gets 100 GB, the agreed maximum.
  memory { task.attempt >= 3 ? 100.GB :
           (acc in ['RF00001', 'RF00005', 'RF00017', 'RF00026', 'RF00177', 'RF01959',
                    'RF01960', 'RF02540', 'RF02541', 'RF02542', 'RF02543'] ? 32.GB : 8.GB) * task.attempt }
  time { "${Math.min((acc in ['RF00001', 'RF00005', 'RF00017', 'RF00026', 'RF00177', 'RF01959',
                              'RF01960', 'RF02540', 'RF02541', 'RF02542', 'RF02543'] ? 60 : 20) * task.attempt, 72)}h" }
  // 130-145 = killed (OOM/time limit): retry with more resources, otherwise stop as before
  errorStrategy { task.exitStatus in (130..145) && task.attempt <= 2 ? 'retry' : 'ignore' }
  maxRetries 2
  publishDir "${params.release}/full_alignments", mode: "copy"

  input:
  val(acc)

  output:
  path("${acc}.sto")

  script:
  """
  rfco.pl '$acc'
  cd '$acc'
  rfmake.pl -a -forcethr
  cd ..
  mv $acc/align "${acc}.sto"
  """
}

workflow GENERATE_FULL_ALIGNMENTS {
  take:
  accessions
  emit:
  full_alignments
  main:
  accessions | BUILD_ALIGNMENT | set { full_alignments }
}
