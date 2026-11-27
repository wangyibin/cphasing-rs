//! Exercise the real command and its distinct unsupported-layout exit status.
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn run(args: &[&str], wd: &Path) -> Output {
    Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .args(args)
        .current_dir(wd)
        .output()
        .unwrap()
}
fn ok(out: Output) {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn copy_modes_keep_high_coordinates_and_atomically_publish() {
    let temp = tempfile::tempdir().unwrap();
    let wd = temp.path();
    fs::write(wd.join("input.pairs"),"#chromsize: u 5000000000\n#columns: chrom1 pos1 chrom2 pos2 mapq\nu\t1\tu\t5000000000\t60\n").unwrap();
    ok(run(
        &[
            "pairs2cool",
            "input.pairs",
            "-b",
            "1000000000",
            "-t",
            "1",
            "-o",
            "input.cool",
        ],
        wd,
    ));
    let agp = "F\t1\t5000000000\t1\tW\tu\t1\t5000000000\t+\nR\t1\t5000000000\t1\tW\tu\t1\t5000000000\t-\n";
    fs::write(wd.join("layout.agp"), agp).unwrap();
    for (flag, w) in [("--auto-copy", 0.25), ("--no-auto-copy", 1.)] {
        ok(run(
            &[
                "chromcool",
                "input.cool",
                "--agp",
                "layout.agp",
                "-o",
                "out.cool",
                "--threads",
                "1",
                flag,
            ],
            wd,
        ));
        let f = hdf5::File::open(wd.join("out.cool")).unwrap();
        let c = f.dataset("pixels/count").unwrap();
        assert!(if w == 1. {
            c.dtype().unwrap().is::<i64>()
        } else {
            c.dtype().unwrap().is::<f64>()
        });
        assert_eq!(c.read_raw::<f64>().unwrap(), vec![w; 4]);
        assert_eq!(
            f.dataset("pixels/bin1_id")
                .unwrap()
                .read_raw::<i32>()
                .unwrap(),
            [0, 0, 4, 5]
        );
        assert_eq!(
            f.dataset("pixels/bin2_id")
                .unwrap()
                .read_raw::<i32>()
                .unwrap(),
            [4, 5, 9, 9]
        );
        assert_eq!(
            f.dataset("chroms/length")
                .unwrap()
                .read_raw::<i64>()
                .unwrap(),
            [5_000_000_000; 2]
        );
    }
    let expected = fs::read(wd.join("out.cool")).unwrap();
    fs::copy(wd.join("out.cool"), wd.join("unsupported.cool")).unwrap();
    assert_eq!(
        run(
            &[
                "chromcool",
                "unsupported.cool",
                "--agp",
                "layout.agp",
                "-o",
                "out.cool"
            ],
            wd
        )
        .status
        .code(),
        Some(3)
    );
    fs::write(wd.join("layout.agp"), "broken AGP").unwrap();
    assert_eq!(
        run(
            &[
                "chromcool",
                "input.cool",
                "--agp",
                "layout.agp",
                "-o",
                "out.cool"
            ],
            wd
        )
        .status
        .code(),
        Some(1)
    );
    assert_eq!(fs::read(wd.join("out.cool")).unwrap(), expected);
}
