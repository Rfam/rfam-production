
process FETCH_FAMILIES {
  output:
  path('families')
  
  script:
  """
  set -euo pipefail
  tmp=\$(mktemp)
  cleanup() { rm -f "\$tmp"; }
  trap cleanup EXIT
  # Password via env var so it does not appear in the process list (ps)
  export MYSQL_PWD='${params.db.password}'
  # -sN: no column-name header, which would otherwise become a family "rfam_acc"
  mysql -sN \\
    --host=${params.db.host} \\
    --port=${params.db.port} \\
    --user=${params.db.user} \\
    --database=${params.db.name} \\
    -e "SELECT rfam_acc FROM family" > "\$tmp"
  
  # verify output is not empty
  if [ ! -s "\$tmp" ]; then
    echo "ERROR: Query returned no results" >&2
    exit 1
  fi
  mv "\$tmp" families
  trap - EXIT
  """
}
