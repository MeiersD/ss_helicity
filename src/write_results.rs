use std::collections::HashMap;
use std::path::Path;
use std::fs;
use std::fs::File;
use std::io::{BufWriter, Write};
use crate::per_res::per_res;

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

        let mut writer_per_res_b = match File::create("results/per_res_B.dat") {
            Ok(x)  => BufWriter::new(x),
            Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
        };

        let mut writer_per_res_e = match File::create("results/per_res_E.dat") {
            Ok(x)  => BufWriter::new(x),
            Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
        };

        let mut writer_per_res_beta = match File::create("results/per_res_beta.dat") {
            Ok(x)  => BufWriter::new(x),
            Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
        };

        let mut writer_per_res_g = match File::create("results/per_res_G.dat") {
            Ok(x)  => BufWriter::new(x),
            Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
        };

        let mut writer_per_res_h = match File::create("results/per_res_H.dat") {
            Ok(x)  => BufWriter::new(x),
            Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
        };

        let mut writer_per_res_i = match File::create("results/per_res_I.dat") {
            Ok(x)  => BufWriter::new(x),
            Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
        };

        let mut writer_per_res_helix = match File::create("results/per_res_helix.dat") {
            Ok(x)  => BufWriter::new(x),
            Err(e) => panic!("Failed to open new dat file. Your error is: {}\n Enjoy!", e)
        };

        // assemble the hashmap holding per_res data
        let starting_array : [i32; 5] = [0; 5];
        let mut map: HashMap<u32, [i32; 5]> = HashMap::new();
        for i in 1..(*nres+2) { // +1 so we can hold the empty value for xmgrace
            map.insert(i, starting_array);
        }

        // this loop actually does not take that long to run.
        println!("Compiling DSSP outputs...");
        for i in 1..(nframes+1) {

            // write results for timeseries
            let result_tuple = get_ss_number_dssp(&format!("dssp/snapshot_{}.dat", i));
            let ss_count : [u64; 5] = result_tuple.0;
            writeln!(writer_b, "{:>10}       {}", (i as f32)*dt, (ss_count[0] as f32)*(100.0/(*nres as f32))).expect("failed to write B");
            writeln!(writer_e, "{:>10}       {}", (i as f32)*dt, (ss_count[1] as f32)*(100.0/(*nres as f32))).expect("failed to write E");
            writeln!(writer_h, "{:>10}       {}", (i as f32)*dt, (ss_count[2] as f32)*(100.0/(*nres as f32))).expect("failed to write H");
            writeln!(writer_g, "{:>10}       {}", (i as f32)*dt, (ss_count[3] as f32)*(100.0/(*nres as f32))).expect("failed to write G");
            writeln!(writer_i, "{:>10}       {}", (i as f32)*dt, (ss_count[4] as f32)*(100.0/(*nres as f32))).expect("failed to write I");
            writeln!(writer_b_total, "{:>10}       {}", (i as f32)*dt, ((ss_count[0] + ss_count[1]) as f32)*(100.0/(*nres as f32))).expect("failed to write B total");
            writeln!(writer_total, "{:>10}       {}", (i as f32)*dt, ((ss_count[2] + ss_count[3] + ss_count[4]) as f32)*(100.0/(*nres as f32))).expect("failed to write total");

            // write results for per_res
            match result_tuple.1 {
                Option::Some(x) => {
                    for j in 1..(*nres+2) {
                        let new_array : &[i32; 5] = x.get(&j).expect("failed to write result_tuple.1");
                        let old_array : &[i32; 5] = map.get(&j).expect("failed to read from map");
                        map.insert(j, add(*new_array, *old_array)); 
                    }
                }
                Option::None    => {panic!("Nothing was being written for the per_res results. Likely this is not your (the user's) fault, but the fault of the person who made this code")}
            }
            
        }
        for i in 1..(*nres+2) {
            let b_count : f32 = map.get(&i).expect("failed to get SS count")[0] as f32;
            let e_count : f32 = map.get(&i).expect("failed to get SS count")[1] as f32;
            let h_count : f32 = map.get(&i).expect("failed to get SS count")[2] as f32;
            let g_count : f32 = map.get(&i).expect("failed to get SS count")[3] as f32;
            let i_count : f32 = map.get(&i).expect("failed to get SS count")[4] as f32;
            writeln!(writer_per_res_b, "{} {}", i, b_count*(100.0/(*nres as f32))).expect("failed to write per res B");
            writeln!(writer_per_res_e, "{} {}", i, e_count*(100.0/(*nres as f32))).expect("failed to write per res E");
            writeln!(writer_per_res_h, "{} {}", i, h_count*(100.0/(*nres as f32))).expect("failed to write per res H");
            writeln!(writer_per_res_g, "{} {}", i, g_count*(100.0/(*nres as f32))).expect("failed to write per res G");
            writeln!(writer_per_res_i, "{} {}", i, i_count*(100.0/(*nres as f32))).expect("failed to write per res I");
            writeln!(writer_per_res_beta, "{} {}", i, (b_count + e_count)*(100.0/(*nres as f32))).expect("failed to write per res beta");
            writeln!(writer_per_res_helix, "{} {}", i, (h_count + g_count + i_count)*(100.0/(*nres as f32))).expect("failed to write per res helix");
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

    per_res();
    
}

fn add(a: [i32; 5], b: [i32; 5]) -> [i32; 5] {
    let mut z: [i32; 5] = [0, 0, 0, 0, 0];
    for (i, (aval, bval)) in a.iter().zip(&b).enumerate() {
        z[i] = aval + bval;
    }
    z
}
