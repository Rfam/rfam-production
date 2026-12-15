// Full alignments for the families in family_list, split so that no single job has
// to align a whole large family:
//   PREPARE      rfco.pl + rfmake.pl -forcethr (no -a): writes SCORES, the hits
//                above GA
//   SPLIT        split SCORES into chunks of bounded work
//   ALIGN_CHUNK  fetch the chunk's sequences and cmalign them, with the same
//                options rfmake -a uses
//   MERGE        join the chunk alignments in order (esl-alimerge)
// cmalign aligns each sequence to the CM independently, so the merged alignment
// matches a single cmalign run over all hits.
// Every listed family is built, and replaces any alignment already published.

// One chunk holds at most chunk_nt nucleotides and at most chunk_seqs sequences.
// cmalign takes roughly 1-2 ms per nucleotide per CPU, whatever the CM length, so
// 5e6 nt is about 1.5-3 CPU-hours.
params.backfill_chunk_nt = 5000000
params.backfill_chunk_seqs = 50000

// Most hits; rfmake holds all of them in memory (RF00005 was killed at 5 GB in 15.1)
params.backfill_largest = ['RF00001', 'RF00005', 'RF00017', 'RF00026', 'RF00177', 'RF01959',
                                  'RF01960', 'RF02540', 'RF02541', 'RF02542', 'RF02543']

process PREPARE {
  tag { "$acc" }
  maxForks 60
  memory { (acc in params.backfill_largest ? 32.GB : 8.GB) * task.attempt }
  time { 24.h * task.attempt }
  errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
  maxRetries 2

  input:
  val(acc)

  output:
  tuple val(acc), path("${acc}/CM"), path("${acc}/SCORES")

  script:
  """
  rfco.pl '$acc'
  cd '$acc'
  # -notaxinfo: taxinfo is not needed here, and building it loads all of outlist and
  # species into memory (RF04176, 7.6M hits, was killed at 8 GB after writing SCORES)
  rfmake.pl -forcethr -notaxinfo
  """
}

// Runs inside the head job: a few seconds of awk, not worth a cluster job.
// Kept apart from PREPARE so that changing the chunk size does not rerun rfmake.
process SPLIT {
  tag { "$acc" }
  executor 'local'
  cpus 1
  memory 1.GB
  errorStrategy { task.attempt <= 2 ? 'retry' : 'finish' }
  maxRetries 2

  input:
  tuple val(acc), path(cm), path(scores)

  output:
  // empty SCORES (no hits above GA) -> no chunks -> nothing emitted
  tuple val(acc), path(cm), path("chunk.*"), optional: true

  script:
  """
  awk -v max_nt=${params.backfill_chunk_nt} \
      -v max_seqs=${params.backfill_chunk_seqs} '
    {
      len = (\$2 > \$3 ? \$2 - \$3 : \$3 - \$2) + 1
      if (n > 0 && (nt + len > max_nt || n >= max_seqs)) { close(f); c++; nt = 0; n = 0 }
      f = sprintf("chunk.%05d", c)
      print \$1, \$2, \$3, \$4 > f
      nt += len
      n++
    }' '$scores'
  """
}

process ALIGN_CHUNK {
  tag { "${acc}:${chunk.name}" }
  maxForks 2000
  cpus 4
  memory { 8.GB * task.attempt**2 }
  time { 12.h * task.attempt }
  errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
  maxRetries 2

  beforeScript { task.attempt > 1 ? "cmalign() { command cmalign --mxsize ${task.memory.toMega().intdiv(2*task.cpus)} \"\$@\"; }; export -f cmalign" : '' }
  
  input:
  tuple val(acc), path(cm), path(chunk)

  output:
  tuple val(acc), path("${chunk.name}.sto")

  script:
  """
  esl-sfetch -Cf '${params.rfamseqfa}' '$chunk' > seqs.fa
  cmalign --cpu ${task.cpus} -o '${chunk.name}.sto' --outformat pfam --noprob '$cm' seqs.fa > alignout
  """
}

process MERGE {
  tag { "$acc" }
  memory { 4.GB * task.attempt }
  time { 12.h * task.attempt }
  errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
  maxRetries 2
  publishDir "${params.release}/full_alignments", mode: "copy", overwrite: true

  input:
  tuple val(acc), path(alignments)

  output:
  path("${acc}.sto")

  script:
  """
  printf '%s\\n' ${alignments.join(' ')} > chunks.list
  if [ "\$(wc -l < chunks.list)" -eq 1 ]; then
    cp "\$(cat chunks.list)" '${acc}.sto'
  else
    esl-alimerge --small --rna --outformat pfam -o '${acc}.sto' --list chunks.list
  fi
  """
}

workflow GENERATE_FULL_ALIGNMENTS_BACKFILL {
  take:
  family_list // comma-separated accessions

  main:
  // fail now rather than in every chunk, hours later
  file(params.rfamseqfa, checkIfExists: true)
  file("${params.rfamseqfa}.ssi", checkIfExists: true)

  channel.fromList(family_list.tokenize(', ').unique()) | set { accessions }

  accessions
    | PREPARE
    | SPLIT
    | map { acc, cm, chunks ->
        def list = chunks instanceof List ? chunks : [chunks]
        // groupKey lets MERGE start as soon as this family's chunks are done;
        // a family with a failed chunk never completes its group and is dropped
        [groupKey(acc, list.size()), cm, list]
      }
    | transpose
    | ALIGN_CHUNK
    | groupTuple
    // chunks finish in any order; sort by name (chunk.00000, chunk.00001, ...) so the
    // merge follows SCORES order and MERGE's inputs, hence its cache key, are stable
    | map { acc, alignments -> [acc.toString(), alignments.sort { sto -> sto.name }] }
    | MERGE
    | set { full_alignments }

  // failed tasks are ignored, so name the families that ended up without an alignment
  accessions
    | map { acc -> [acc, true] }
    | join(full_alignments.map { sto -> [sto.baseName, sto] }, remainder: true)
    | filter { row -> row[2] == null }
    | map { row -> row[0] }
    | collect
    | subscribe { missing ->
        log.error "No full alignment for ${missing.size()} families (failed, or no hits above GA): ${missing.sort().join(' ')}"
      }

  emit:
  full_alignments
}
