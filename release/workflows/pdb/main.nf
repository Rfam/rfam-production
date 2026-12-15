process BUILD {
  publishDir "${params.release}", mode: "copy"

  input:
  path(query)

  output:
  path("Rfam.pdb.gz")

  script:
  """
  export MYSQL_PWD='${params.db.password}'
  mysql \
    --host=${params.db.host} \
    --port=${params.db.port} \
    --user=${params.db.user} \
    --database=${params.db.name} \
    < $query > Rfam.pdb
  gzip Rfam.pdb
  """
}

workflow GENERATE_PDB {
  main:
    Channel.fromPath("${moduleDir}/sql/pdb.sql") | BUILD | set { pdb }
  emit:
    pdb
}
