use rust_htslib::{bcf::index, bgzf};
use std::{fs, io::Write, process::Command};

fn assert_concat(bed: &str, expected_fasta: &str) {
    let dir = tempfile::tempdir_in(".").unwrap();
    let path = dir.path();
    // Six distinct four-base monomers: AAAC, CCGT, GATC, TTAG, ACGA, GTTC.
    fs::write(path.join("ref.fa"), ">chr1\nAAACCCGTGATCTTAGACGAGTTC\n").unwrap();
    fs::write(path.join("reads.bed"), bed).unwrap();

    let vcf = path.join("sample.vcf.gz");
    {
        let mut writer = bgzf::Writer::from_path(&vcf).unwrap();
        writer
            .write_all(
                b"##fileformat=VCFv4.2\n\
                  ##contig=<ID=chr1,length=24>\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t10\t.\tA\tC\t.\tPASS\t.\n",
            )
            .unwrap();
    }
    index::build(&vcf, None, 1, index::Type::Tbx).unwrap();

    let output = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .current_dir(path)
        .args([
            "simulator",
            "concat",
            "ref.fa",
            "sample.vcf.gz",
            "reads.bed",
            "-o",
            "reads.fa",
        ])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        fs::read_to_string(path.join("reads.fa")).unwrap(),
        expected_fasta
    );
}

#[test]
fn empty_bed_writes_no_records() {
    assert_concat("", "");
}

#[test]
fn single_read_writes_both_monomers() {
    assert_concat("chr1\t0\t4\tA\nchr1\t4\t8\tA\n", ">A_sample\nAAACCCGT\n");
}

#[test]
fn three_reads_keep_their_monomers() {
    // B starts with the SNP-containing monomer (GATC -> GCTC).
    assert_concat(
        "chr1\t0\t4\tA\nchr1\t4\t8\tA\n\
         chr1\t8\t12\tB\nchr1\t12\t16\tB\n\
         chr1\t16\t20\tC\nchr1\t20\t24\tC\n",
        ">A_sample\nAAACCCGT\n>B_sample\nGCTCTTAG\n>C_sample\nACGAGTTC\n",
    );
}

#[test]
fn mixed_read_orders_preserve_bed_order() {
    assert_concat(
        "chr1\t12\t16\tC\n\
         chr1\t20\t24\tA\nchr1\t0\t4\tA\nchr1\t16\t20\tA\n\
         chr1\t4\t8\tB\nchr1\t8\t12\tB\n",
        ">C_sample\nTTAG\n>A_sample\nGTTCAAACACGA\n>B_sample\nCCGTGCTC\n",
    );
}
