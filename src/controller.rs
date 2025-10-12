
use std::path::Path;
use std::fs;
use std::fs::File;
use std::io::{BufWriter, Write};

// once all of the frames are available, this writes the results/ folder
pub fn write_results(mode: &String, nframes: &u64, nres: &u32, dt: &f32) {

    /*##########################################*/
    //# Compile data
    /*#########################################*/
    if !Path::new("./results").exists() {fs::create_dir_all("results").expect("could not create frames dir")}

    // set up the writers shared by both dssp and stride
    let mut writer_h = match File::create(&format!("results/{}_timeseries_H.dat", mode)) {
        Ok(x)  => BufWriter::new(x),
        Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
    };
    writeln!(writer_h, "# TIME         HELIX").expect("failed to write the header");

    let mut writer_g = match File::create(&format!("results/{}_timeseries_G.dat", mode)) {
        Ok(x)  => BufWriter::new(x),
        Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
    };
    writeln!(writer_g, "# TIME      310HELIX").expect("failed to write the header");

    let mut writer_i = match File::create(&format!("results/{}_timeseries_I.dat", mode)) {
        Ok(x)  => BufWriter::new(x),
        Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
    };
    writeln!(writer_i, "# TIME       PIHELIX").expect("failed to write the header");

    /*####################################################*/
    //#
    /*# COMMENT OUT THE TYPES OF SS WHICH YOU DO NOT NEED*/
    //# meiers note: i would not reccommend doing this, this part of the script takes only a few minutes to run
    //#
    /*####################################################*/
     
    if mode == "dssp"{
        use crate::oxidized::get_ss_number_dssp;

        // set up the rest of the writers used by only dssp
        let mut writer_b = match File::create(&format!("results/{}_timeseries_B.dat", mode)) {
            Ok(x)  => BufWriter::new(x),
            Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
        };
        writeln!(writer_b, "# TIME         BRIDGE").expect("failed to write the header");

        let mut writer_e = match File::create(&format!("results/{}_timeseries_E.dat", mode)) {
            Ok(x)  => BufWriter::new(x),
            Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
        };
        writeln!(writer_e, "# TIME         STRAND").expect("failed to write the header");

        let mut writer_b_total = match File::create(&format!("results/{}_timeseries_B_total.dat", mode)) {
            Ok(x)  => BufWriter::new(x),
            Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
        };
        writeln!(writer_b_total, "# TIME       ALLBETA").expect("failed to write the header");

        let mut writer_total = match File::create(&format!("results/{}_timeseries_total.dat", mode)) {
            Ok(x)  => BufWriter::new(x),
            Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
        };
        writeln!(writer_total, "# TIME       ALLHELIX").expect("failed to write the header");

        // this loop actually does not take that long to run.
        println!("Compiling DSSP outputs...");
        for i in 1..(nframes+1) {
            let ss_count : [u64; 5] = get_ss_number_dssp(&format!("dssp/snapshot_{}.dat", i));
            writeln!(writer_b, "{:>10}       {}", (i as f32)*dt, (ss_count[0] as f32)*(100.0/(*nres as f32))).expect("failed to write B");
            writeln!(writer_e, "{:>10}       {}", (i as f32)*dt, (ss_count[0] as f32)*(100.0/(*nres as f32))).expect("failed to write E");
            writeln!(writer_h, "{:>10}       {}", (i as f32)*dt, (ss_count[0] as f32)*(100.0/(*nres as f32))).expect("failed to write H");
            writeln!(writer_g, "{:>10}       {}", (i as f32)*dt, (ss_count[0] as f32)*(100.0/(*nres as f32))).expect("failed to write G");
            writeln!(writer_i, "{:>10}       {}", (i as f32)*dt, (ss_count[0] as f32)*(100.0/(*nres as f32))).expect("failed to write I");
            writeln!(writer_b_total, "{:>10}       {}", (i as f32)*dt, ((ss_count[0] + ss_count[1]) as f32)*(100.0/(*nres as f32))).expect("failed to write B total");
            writeln!(writer_total, "{:>10}       {}", (i as f32)*dt, ((ss_count[2] + ss_count[3] + ss_count[4]) as f32)*(100.0/(*nres as f32))).expect("failed to write total");
        }

    } else if mode == "stride" {
        use crate::oxidized::get_ss_number_stride;

        println!("Compiling STRIDE outputs...");
        for i in 1..(nframes+1) {
            let ss_count : [u64; 3] = get_ss_number_stride(&format!("stride/snapshot_{}.dat", i));
            writeln!(writer_h, "{:>10}       {}", (i as f32)*dt, (ss_count[0] as f32)*(100.0/(*nres as f32))).expect("failed to write H");
            writeln!(writer_g, "{:>10}       {}", (i as f32)*dt, (ss_count[1] as f32)*(100.0/(*nres as f32))).expect("failed to write G");
            writeln!(writer_i, "{:>10}       {}", (i as f32)*dt, (ss_count[2] as f32)*(100.0/(*nres as f32))).expect("failed to write I");
        }
    }
}
