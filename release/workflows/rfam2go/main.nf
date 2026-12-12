process BUILD {
  output:
  path('rfam2go')

  script:
  """
  perl ${params.perl_path}/export/rfam2go.pl
  """
}

process ADD_HEADER {
  publishDir "${params.release}/rfam2go", mode: "copy"

  input:
  path("headerless")

  output:
  path("rfam2go")

  script:
  // params.release is the release directory; version and date live in params.release_info
  """
  cat <<EOS >rfam2go
  !version date: ${params.release_info.date}
  !description: A mapping of GO terms to Rfam release ${params.release_info.version}
  !external resource: https://rfam.org/
  !citation: Ontiveros-Palacios et al. (2025) Nucl. Acids Res. D1: D258–D267
  !contact: rfam-help@ebi.ac.uk
  !
  EOS
  cat ${headerless} >>rfam2go
  """
}

process MD5 {
  publishDir "${params.release}/rfam2go", mode: "copy"

  input:
  path(rfam2go)

  output:
  path('md5.txt')

  script:
  """
  md5sum $rfam2go > md5.txt
  """
}

workflow GENERATE_RFAM2GO {
  main:
    BUILD | ADD_HEADER | set { rfam2go }
    rfam2go | MD5 | set { rfam2go_md5 }
  emit:
    rfam2go
    rfam2go_md5
}
