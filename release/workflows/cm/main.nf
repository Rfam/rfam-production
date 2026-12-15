process BUILD {
  tag "${acc}"
  maxForks 30
  errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }
  maxRetries 3
  memory { 
    [2.GB, 30.GB, 120.GB][task.attempt - 1] ?: 120.GB
  }

  input:
  tuple val(acc), path(seed)

  output:
  path("${acc}.cm")

  script:
  """
  writeAnnotatedCM.pl '${acc}'
  mv '${acc}.CM' initial.cm
  grep -v DESC initial.cm > '${acc}.nodesc.cm'
  seed-desc-to-cm.pl '${seed}' '${acc}.nodesc.cm' > '${acc}.cm'
  """
}

process MERGE_CMS {
  publishDir "${params.release}", mode: "copy"

  input:
  // keep original names (RFxxxxx.cm) so they can be sorted by accession
  path(cms)

  output:
  path('Rfam.cm.gz'), emit: cm_gz
  path('Rfam.tar.gz'), emit: cm_tar

  script:
  """
  find . -name '*.cm' -not -name 'Rfam.cm' | sort | xargs -I {} cat {} > Rfam.cm
  gzip Rfam.cm
  # one RFxxxxx.cm per family, as in 15.0; -h stores the CM files, not the staged symlinks
  tar -czhf Rfam.tar.gz RF*.cm
  """
}

workflow GENERATE_CM {
  take:
  seed_alignments
  emit:
  cm_gzip
  all_cms
  main:
  seed_alignments | BUILD | set { all_cms }
  all_cms | collect | MERGE_CMS
  MERGE_CMS.out.cm_gz | set { cm_gzip }
}
