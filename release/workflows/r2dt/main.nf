// R2DT secondary structure diagrams with R-scape covariation.
//
// For each family: export the SEED from SVN, run R-scape on it (same flags as
// the view process SecondaryStructure plugin), draw the curated SEED structure
// with R2DT (overlap-free RNApuzzler layout, covariation rectangles), and store
// one gzipped SVG per family in secondary_structure_image (type params.r2dt.type).
// Intermediate files are deleted inside each task; only the small gzipped SVG
// is kept in the work dir until it is loaded.
//
// Requirements:
//   - singularity enabled for the R2DT process, e.g. in local.config:
//       singularity { enabled = true; autoMounts = true; cacheDir = "$launchDir/singularity" }
//     (processes without a container directive keep running on the host)
//   - RFAM_CONFIG exported in the launching job (rfam-family-pipeline config):
//     the SVN location (svnRepos + svnFamilies) and R-scape (binLocation) are
//     read from it, as the view process does
//   - the type value must exist in the secondary_structure_image.type ENUM
//     before loading; LOAD_R2DT checks this and fails otherwise
//
// Optional params (defaults below):
//   params.r2dt.families    file with one rfam_acc per line (default: all families in the DB)
//   params.r2dt.type        type stored in secondary_structure_image (default 'r2dt')
//   params.r2dt.load        write to the DB (default true); false = stop after drawing
//   params.r2dt.container   R2DT image (pin a version tag for reproducible releases)
//   params.r2dt.max_forks   concurrent R-scape / R2DT tasks

process R2DT_FAMILIES {
  output:
  path('families')

  script:
  """
  export MYSQL_PWD='${params.db.password}'
  mysql -sN \
    --host=${params.db.host} \
    --port=${params.db.port} \
    --user=${params.db.user} \
    --database=${params.db.name} \
    -e "SELECT rfam_acc FROM family ORDER BY rfam_acc" > families
  [ -s families ] || { echo "ERROR: no families returned" >&2; exit 1; }
  """
}

process RSCAPE {
  tag "$acc"
  maxForks params.r2dt?.max_forks ?: 50
  memory { (acc in ['RF00005', 'RF00177', 'RF02540', 'RF02541', 'RF02542', 'RF02543'] ? 16.GB : 4.GB) * task.attempt }
  time { (acc in ['RF00005', 'RF00177', 'RF02540', 'RF02541', 'RF02542', 'RF02543'] ? 12.h : 2.h) * task.attempt }
  errorStrategy { task.exitStatus in ((130..145) + 104) && task.attempt <= 2 ? 'retry' : 'ignore' }
  maxRetries 2

  input:
  val(acc)

  output:
  tuple val(acc), path("${acc}.R2R.sto"), optional: true

  script:
  """
  set -euo pipefail

  # SVN location and R-scape binary come from the Rfam config (\$RFAM_CONFIG,
  # overridden by rfam_local.conf next to it), like the view process
  : "\${RFAM_CONFIG:?RFAM_CONFIG must be set}"
  conf() {
    local local_conf="\$(dirname "\$RFAM_CONFIG")/rfam_local.conf" v=""
    [ -f "\$local_conf" ] && v=\$(awk -v k="\$1" '\$1==k {print \$2; exit}' "\$local_conf")
    [ -n "\$v" ] || v=\$(awk -v k="\$1" '\$1==k {print \$2; exit}' "\$RFAM_CONFIG")
    [ -n "\$v" ] || { echo "ERROR: \$1 not found in \$RFAM_CONFIG" >&2; exit 1; }
    echo "\$v"
  }
  svn_families="\$(conf svnRepos)"; svn_families="\${svn_families%/}/\$(conf svnFamilies)"
  rscape_bin="\$(conf binLocation)"; rscape_bin="\${rscape_bin%/}/R-scape"

  # Same preparation and flags as the view process (SecondaryStructure.pm makeRscape)
  svn cat "\$svn_families/${acc}/SEED" | grep -v '^#=GF' > ${acc}.sto
  mkdir rscape
  rc=0
  "\$rscape_bin" --outdir rscape --informat stockholm -s --Rfam --cacofold ${acc}.sto > rscape.log 2>&1 || rc=\$?

  # Keep the R2R Stockholm of the curated SEED structure (not the CaCoFold one).
  # It is missing when the SEED has no base pairs: the family is skipped.
  sto=\$(find rscape -name '*.R2R.sto' ! -name '*.cacofold.R2R.sto' | head -1)
  if [ -n "\$sto" ]; then
    mv "\$sto" ${acc}.R2R.sto
  elif [ "\$rc" -ne 0 ]; then
    echo "ERROR: R-scape failed for ${acc} (exit \$rc)" >&2
    cat rscape.log >&2
    exit "\$rc"
  else
    echo "SKIP ${acc}: R-scape produced no R2R.sto for the SEED structure"
  fi
  rm -rf rscape rscape.log ${acc}.sto
  """
}

process R2DT {
  tag "$acc"
  maxForks params.r2dt?.max_forks ?: 50
  container params.r2dt?.container ?: 'docker://rnacentral/r2dt'
  // R2DT writes temporary files inside the image tree
  containerOptions '--writable-tmpfs'
  memory { (acc in ['RF00005', 'RF00177', 'RF02540', 'RF02541', 'RF02542', 'RF02543'] ? 16.GB : 4.GB) * task.attempt }
  time { (acc in ['RF00005', 'RF00177', 'RF02540', 'RF02541', 'RF02542', 'RF02543'] ? 12.h : 2.h) * task.attempt }
  errorStrategy { task.exitStatus in ((130..145) + 104) && task.attempt <= 2 ? 'retry' : 'ignore' }
  maxRetries 2

  input:
  tuple val(acc), path(sto)

  output:
  tuple val(acc), path("${acc}.svg.gz")

  script:
  """
  set -euo pipefail
  r2dt.py stockholm ${sto} out > r2dt.log 2>&1

  # One image per family: the covariation diagram, or the plain diagram if
  # R2DT found no covariation annotation to draw.
  svg=\$(find out -name '*.covariation.svg' | head -1)
  [ -n "\$svg" ] || svg=\$(find out -name '*.svg' ! -name '*.covariation.svg' | head -1)
  if [ -z "\$svg" ]; then
    echo "ERROR: R2DT produced no SVG for ${acc}" >&2
    cat r2dt.log >&2
    exit 1
  fi
  echo "${acc}: using \$(basename \$svg)"
  gzip -9nc "\$svg" > ${acc}.svg.gz
  rm -rf out r2dt.log
  """
}

process LOAD_R2DT {
  tag "$acc"
  executor 'local'
  maxForks 5

  input:
  tuple val(acc), path(svg_gz)

  output:
  val(acc)

  script:
  """
  set -euo pipefail
  export MYSQL_PWD='${params.db.password}'
  db() {
    mysql -sN \
      --host=${params.db.host} \
      --port=${params.db.port} \
      --user=${params.db.user} \
      --database=${params.db.name} "\$@"
  }

  # Refuse to load if the ENUM does not accept the type: without strict mode
  # MySQL would silently store an empty type instead.
  db -e "SELECT COLUMN_TYPE FROM information_schema.COLUMNS
         WHERE TABLE_SCHEMA=DATABASE() AND TABLE_NAME='secondary_structure_image'
           AND COLUMN_NAME='type'" | grep -q "'${params.r2dt?.type ?: 'r2dt'}'" || {
    echo "ERROR: '${params.r2dt?.type ?: 'r2dt'}' is not in secondary_structure_image.type ENUM" >&2
    exit 1
  }

  # Replace any previous image of this type, in one transaction
  {
    echo "START TRANSACTION;"
    echo "DELETE FROM secondary_structure_image WHERE rfam_acc='${acc}' AND type='${params.r2dt?.type ?: 'r2dt'}';"
    printf "INSERT INTO secondary_structure_image (rfam_acc, type, image) VALUES ('${acc}', '${params.r2dt?.type ?: 'r2dt'}', UNHEX('"
    od -An -v -tx1 ${svg_gz} | tr -d ' \\n'
    echo "'));"
    echo "COMMIT;"
  } > load.sql
  db < load.sql
  rm -f load.sql
  """
}

process SUMMARY {
  executor 'local'

  input:
  val(all)
  val(done)

  exec:
  def missing = ((all as Set) - (done as Set)).sort()
  println "R2DT: ${all.size()} families, ${done.size()} done, ${missing.size()} without an image"
  if (missing) {
    println "R2DT: without an image (no SEED structure, or failed - see work dirs): ${missing.join(' ')}"
  }
}

workflow GENERATE_R2DT {
  main:
    def fam_file = params.r2dt?.families
    families = fam_file
      ? channel.fromPath(fam_file, checkIfExists: true)
      : R2DT_FAMILIES()

    families
      | splitText
      | map { line -> line.trim() }
      | filter { acc -> acc }
      | set { accs }

    accs | RSCAPE | R2DT | set { svgs }

    done = params.r2dt?.load != false ? LOAD_R2DT(svgs) : svgs.map { acc, _svg -> acc }

    SUMMARY(accs.toList(), done.toList())
}
