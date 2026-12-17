process BUILD {
  publishDir "${params.release}", mode: "copy"

  input:
  path(query)

  output:
  path("Rfam.clanin")

  script:
  """
  set -euo pipefail
  
  tmp=\$(mktemp)
  cleanup() { rm -f "\$tmp"; }
  trap cleanup EXIT

  # Password via env var so it does not appear in the process list (ps)
  export MYSQL_PWD='${params.db.password}'
  # -sNr: tab-separated, no column-name header, raw (real tabs, not "\\t")
  mysql -sNr \
    --host=${params.db.host} \
    --port=${params.db.port} \
    --user=${params.db.user} \
    --database=${params.db.name} \
    < "${query}" > "\$tmp"

  # verify output is not empty
  if [ ! -s "\$tmp" ]; then
    echo "ERROR: Query returned no results" >&2
    exit 1
  fi
  
  mv "\$tmp" Rfam.clanin
  trap - EXIT
  """
}

workflow GENERATE_CLANIN {
  emit:
  clanin
  main:
  channel.fromPath("${moduleDir}/sql/clanin.sql") | BUILD | set { clanin }
}
