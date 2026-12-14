process BUILD {
  publishDir "${params.release}", mode: "copy"

  input:
  path(query)

  output:
  path("Rfam.full_region.gz")

  script:
  // --quick streams rows instead of buffering the whole table in client memory
  """
  export MYSQL_PWD='${params.db.password}'
  mysql --quick \
    --host=${params.db.host} \
    --port=${params.db.port} \
    --user=${params.db.user} \
    --database=${params.db.name} \
    < $query > Rfam.full_region
  gzip Rfam.full_region
  """
}

workflow GENERATE_FULL_REGION {
  main:
    Channel.fromPath("${moduleDir}/sql/full_region.sql") | BUILD | set { full_region }
  emit:
    full_region
}
