process FETCH_UUIDS {
  input:
  val(_flag)

  output:
  file('family_info')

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
  memory { ["RF00002", "RF00005", "RF00177", "RF02542"].contains(acc) ? "20GB" : "10GB" }
  maxForks 1 // 20 Lower concurrency to reduce the likelihood of db deadlocks
  errorStrategy 'ignore'

  input:
  tuple val(acc), val(uuid)

  """
  # rfam-family-pipeline repo must be cloned and installed
  rfam_family_view.pl -id $uuid -f $acc family
  """
}

workflow RUN_VIEW_PROCESS {
  main:
    FETCH_UUIDS(true) \
    | splitCsv(sep: "\t") \
    | VIEW_PROCESS
}
