process FETCH_UUIDS {
  input:
  val(_flag)

  output:
  path('family_info')

  script:
  """
  # Password via env var so it does not appear in the process list (ps)
  export MYSQL_PWD='${params.db.password}'
  # -sN: tab-separated output without the column-name header row
  mysql -sN \
    --host=${params.db.host} \
    --port=${params.db.port} \
    --user=${params.db.user} \
    --database=${params.db.name} \
  <<< "select rfam_acc, uuid from _post_process where status='PEND'" > family_info
  """
}

process VIEW_PROCESS {
  tag { "$acc" }
  memory { (["RF00002", "RF00005", "RF00177", "RF02542"].contains(acc) ? 20.GB : 10.GB) * task.attempt }
  time { 20.h * task.attempt }
  maxForks params.view_process.max_forks ?: 5   // >1 risks rfam_live db deadlocks; failures are caught by CHECK_STATUS
  errorStrategy { task.exitStatus in ((130..145) + 104 + (175..177)) && task.attempt <= 3 ? 'retry' : 'ignore' }
  maxRetries 3

  input:
  tuple val(acc), val(uuid)

  output:
  val(acc)

  script:
  """
  # rfam-family-pipeline repo must be cloned and installed
  rfam_family_view.pl -id $uuid -f $acc family
  """
}

// Runs once after all VIEW_PROCESS tasks finish (including ignored failures)
// and fails the pipeline if any family was left in RUN or FAIL state.
process CHECK_STATUS {
  input:
  val(_done)

  script:
  """
  export MYSQL_PWD='${params.db.password}'
  n=\$(mysql -sN \
    --host=${params.db.host} \
    --port=${params.db.port} \
    --user=${params.db.user} \
    --database=${params.db.name} \
  <<< "select count(*) from _post_process where status in ('RUN','FAIL')")
  if [ "\$n" -ne 0 ]; then
    echo "\$n families left in RUN/FAIL state in _post_process" >&2
    exit 1
  fi
  """
}

workflow RUN_VIEW_PROCESS {
  main:
    FETCH_UUIDS(true) \
    | splitCsv(sep: "\t") \
    | VIEW_PROCESS \
    | collect \
    | ifEmpty([]) \
    | CHECK_STATUS
}
