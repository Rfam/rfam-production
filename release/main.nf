#!/usr/bin/env nextflow

nextflow.enable.dsl = 2
nextflow.preview.output = true

// Families whose full alignment failed in 15.2; set to '' to skip the backfill.
params.full_aln_backfill = 'RF00004,RF00005,RF00009,RF00012,RF00023,RF00028,RF00030,RF00100,RF00177,RF00547,RF01272,RF01582,RF01766,RF01959,RF01960,RF02041,RF02267,RF02462,RF02540,RF02541,RF02542,RF02543,RF02746,RF02862,RF04176,RF04474'
// Families whose fasta is rebuilt in chunks (single job too slow); set to '' to skip.
params.fasta_backfill = 'RF00005'

// -- those uncommented below have been completed --
include { FETCH_FAMILIES } from './workflows/fetch_families'

include { GENERATE_3D_SEED } from './workflows/3d_seed'
include { GENERATE_FASTA_FILES } from './workflows/fasta'
include { GENERATE_FASTA_BACKFILL } from './workflows/fasta_backfill'

include { GENERATE_CLANIN } from './workflows/clanin'
include { GENERATE_CM } from './workflows/cm'
include { GENERATE_FULL_ALIGNMENTS } from './workflows/full_alignments'
include { GENERATE_FULL_ALIGNMENTS_BACKFILL } from './workflows/full_alignments_backfill'
include { GENERATE_FULL_REGION } from './workflows/full_region'
include { GENERATE_PDB } from './workflows/pdb'
include { GENERATE_RFAM2GO } from './workflows/rfam2go'
include { GENERATE_SEED } from './workflows/seed'
include { GENERATE_TREE } from './workflows/tree'
include { RUN_VIEW_PROCESS } from './workflows/view_process'
include { LOAD_CM_AND_SEED } from './workflows/load_cm_seed_in_db'

include { clan_competition } from './workflows/clan_competition'
include { update_stockholm_s3 } from './workflows/update_stockholm_s3'

// nice to do, not crucial - needs fixing
include { prepare_rfam_live } from './workflows/prepare_rfam_live'

// missing params.ena.password, user and hostname
include { UPLOAD_ENA_MAPPING } from './workflows/ena_mapping'

// requires troubleshooting, not compulsory for release
// include { apicuron } from './workflows/apicuron'

// penultimate step
include { stage_rfam_live } from './workflows/stage_rfam_live'
// finally (must be run last)
include { text_search } from './workflows/update_text_search_dev'

workflow {
  main:
    //RUN_VIEW_PROCESS()
    //GENERATE_CLANIN | set { clanin }
    //clan_competition(Channel.of('start'))

//    FETCH_FAMILIES | set { family_file }
//    family_file | splitText | map { it.trim() } | set { families }

    //families | GENERATE_TREE
    //families | GENERATE_FULL_ALIGNMENTS
    //if (params.full_aln_backfill) { GENERATE_FULL_ALIGNMENTS_BACKFILL(params.full_aln_backfill) }
    // //families | GENERATE_SEED | set { seed_alignments }
    // //seed_alignments | GENERATE_CM
//    families | GENERATE_SEED

//    GENERATE_SEED.out.seeds | GENERATE_CM
//    GENERATE_SEED.out.seeds | GENERATE_3D_SEED
//    GENERATE_SEED.out.seeds | GENERATE_FASTA_FILES
//    if (params.fasta_backfill) { GENERATE_FASTA_BACKFILL(GENERATE_SEED.out.seeds, params.fasta_backfill) }
    // Load CM and seed into database
//    LOAD_CM_AND_SEED(
//      GENERATE_CM.out.cm_gzip,
//      GENERATE_SEED.out.seed_gz
//    )

//    GENERATE_PDB | set { pdb }
//    GENERATE_FULL_REGION | set { full_region }
//    GENERATE_RFAM2GO | set { rfam2go }

//    update_stockholm_s3(Channel.of(true))

//    UPLOAD_ENA_MAPPING()

    // run outside the release
    //apicuron(Channel.of('start'))

    // Run these in order, one launch each, after all steps that write to rfam_live:
    // 1. prepare_rfam_live, 2. stage_rfam_live, 3. text_search
    //prepare_rfam_live(Channel.of('start'))
    //stage_rfam_live(Channel.of('start'))

    // Dumps Rfam database XML files, validates them, checks error logs are empty, 
    // creates a release note, and symlinks the data to a dev directory for text search indexing
    text_search(Channel.of('start'))
}


// Deprecated, kept for reference only: the publish/output blocks below are not needed.
// Each process publishes its own output to ${params.release} (set in local.config) with
// publishDir, so the release folder holds all pipeline outputs. At release time, copy
// them from there to the FTP, together with the manually prepared files.
  //publish:
    // Files published to 'ftp' can be copied directly to the final location as they are already complete
   // GENERATE_SEED.out.seed_gz >> 'ftp'
   // GENERATE_CM.out.cm_gzip >> 'ftp'
   // GENERATE_3D_SEED.out.seeds >> 'ftp'
   // clanin >> 'ftp'
   // full_region >> 'ftp'
   // pdb >> 'ftp'

    // These end up as subdirectories within the ftp directory, but are
    // otherwise complete and ready to be put in place
   // rfam2go >> 'rfam2go'
    //GENERATE_FASTA_FILES.out.fasta >> 'fasta_files'
    //GENERATE_FASTA_FILES.out.all_fasta >> 'fasta_files'
    //GENERATE_FULL_ALIGNMENTS.out.full_alignments >> 'full_alignments'

    // This files require further steps before publishing, generally building
    // a tarball, which seems to be an issue for me in nextflow.
   // GENERATE_TREE.out.seed_trees >> 'seed_tree'
   // GENERATE_CM.out.all_cms >> 'Rfam'
//}

// output {
//   ftp {
//     mode 'copy'
//     path 'ftp'
//   }
// 
//   fasta_files {
//     mode 'copy'
//     path 'ftp/fasta_files'
//   }
// 
//   Rfam {
//     mode 'copy'
//   }
// 
//   rfam2go {
//     mode 'copy'
//     path 'ftp/rfam2go'
//   }
// 
//   seed_tree {
//     mode 'copy'
//     path 'Rfam.seed_tree'
//   }
// }
