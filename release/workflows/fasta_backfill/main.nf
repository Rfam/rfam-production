// Rebuilds the fasta files of a few families, in chunks.
//
// esl-sfetch spends ~20 ms per sequence waiting on rfamseq (1.5 TB, on NFS), so the
// single GENERATE_FASTA job for RF00005 (5.3M sequences) can pass its 30 h limit.
// Here each family's ids are split into chunks that are fetched in parallel, then
// concatenated in order, so the result is the same file GENERATE_FASTA makes.

include { FETCH_IDS } from '../fasta'

params.fasta_backfill_chunk_ids = 100000

// Runs inside the head job: a few seconds of split, not worth a cluster job.
process SPLIT_IDS {
  tag "${acc}"
  executor 'local'
  cpus 1
  memory 1.GB

  input:
  tuple val(acc), path(ids)

  output:
  tuple val(acc), path("${acc}.ids.*")

  script:
  """
  split -l ${params.fasta_backfill_chunk_ids} -d -a 5 '${ids}' '${acc}.ids.'
  # no hits above GA: still emit one (empty) chunk, so the family keeps its seed-only fasta
  [ -s '${ids}' ] || touch '${acc}.ids.00000'
  """
}

process FETCH_CHUNK {
  tag "${acc}:${chunk.name}"
  maxForks 200
  memory { 2.GB * task.attempt }
  time '12h'
  errorStrategy 'retry'
  maxRetries 5

  input:
  tuple val(acc), path(chunk)

  output:
  tuple val(acc), path("${chunk.name}.fa")

  script:
  """
  esl-sfetch -Cf '${params.rfamseq.directory}/${params.rfamseq.combined_fasta}' '${chunk}' > '${chunk.name}.fa'
  """
}

process MERGE_FASTA {
  tag "${acc}"
  publishDir "${params.release}/fasta_files", mode: "copy", overwrite: true
  memory { 30.GB * task.attempt }
  time '6h'
  errorStrategy 'retry'
  maxRetries 2

  input:
  tuple val(acc), path(chunks), path(rfam_seed)

  output:
  path("${acc}.fa.gz")

  script:
  // chunks arrive sorted (.00000, .00001, ...), so the order matches a single esl-sfetch run
  """
  esl-reformat fasta '${rfam_seed}' > '${acc}.unsorted.fa'
  cat ${chunks.collect { c -> "'${c}'" }.join(' ')} >> '${acc}.unsorted.fa'
  seqkit rmdup '${acc}.unsorted.fa' | seqkit seq --upper-case > '${acc}.fa'
  gzip '${acc}.fa'
  """
}

workflow GENERATE_FASTA_BACKFILL {
  take:
  all_seeds   // tuple(acc, seed file), as GENERATE_SEED.out.seeds
  family_list // comma-separated accessions

  main:
  def template = file("${projectDir}/workflows/fasta/sql/ids.sql", checkIfExists: true).text
  def wanted = family_list.tokenize(', ').unique()

  all_seeds | filter { acc, _seed -> acc in wanted } | set { seeds }

  seeds
    | map { acc, _seed ->
        def sql = new groovy.text.GStringTemplateEngine().createTemplate(template).make([acc: acc])
        [acc, sql.toString()]
      }
    | FETCH_IDS
    | SPLIT_IDS
    | map { acc, chunks ->
        def list = chunks instanceof List ? chunks : [chunks]
        // groupKey lets MERGE_FASTA start as soon as this family's chunks are done
        [groupKey(acc, list.size()), list]
      }
    | transpose
    | FETCH_CHUNK
    | groupTuple
    // chunks finish in any order; sort by name so the fasta keeps the ids order
    | map { acc, fastas -> [acc.toString(), fastas.sort { fa -> fa.name }] }
    | join(seeds)
    | MERGE_FASTA
    | set { fasta }

  emit:
  fasta
}
