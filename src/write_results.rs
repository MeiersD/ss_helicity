use std::collections::HashMap;
use std::path::Path;
use std::fs;
use std::fs::File;
use std::io::{Write};
use crate::oxidized::get_ss_number_dssp;
use crate::oxidized::get_ss_number_stride;

// useful constants to be used throughout the file
pub(crate) mod output_letters {
    pub(crate) const NUM_WRITER_NAMES : usize = 7;
    pub(crate) const TIMESERIES_NAMES : [&str; NUM_WRITER_NAMES] = ["B", "E", "B_total", "H", "G", "I", "total"];
    pub(crate) const PER_RES_NAMES : [&str; NUM_WRITER_NAMES] = ["B", "E", "beta", "H", "G", "I", "helix"];
    pub(crate) const TIMESERIES_HEADERS : [&str; NUM_WRITER_NAMES] = ["BRIDGE", "STRAND", "ALLBETA", "HELIX", "310HELIX", "PIHELIX", "ALLHELIX"];
}

// once all of the frames are available, this writes the results/ folder
pub fn write_results(mode: &String, nframes: &u64, nres: &u32, dt: &f32, edit: &bool) {

    // make a new results folder if non exists. if one does exist, then it will be overwritten
    if !Path::new("./results").exists() {fs::create_dir_all("results").expect("could not create frames dir")}

    // set up the writers shared by both dssp and stride. Writers are how rust is able to modify
    // files, I have two vectors of writers created, one for timeseries and one for per_res results
    let mut timeseries_writers : Vec<File> = Vec::new();
    let mut per_res_writers : Vec<File> = Vec::new();
    for (i, letter) in output_letters::TIMESERIES_NAMES.iter().enumerate() {
        timeseries_writers.push(File::create(&format!("results/{}_timeseries_{}.dat", mode, letter)).unwrap());
        writeln!(timeseries_writers.last().unwrap(), "# TIME         {}", output_letters::TIMESERIES_HEADERS[i]).unwrap();
    }
    for letter in output_letters::PER_RES_NAMES {
        per_res_writers.push(File::create(&format!("results/per_res_{}_{}.dat", letter, mode)).unwrap());
    }
    
    // DSSP will probably be used more often than stride.
    if mode == "dssp"{

        // assemble the hashmap holding per_res data
        let starting_array : [i32; 5] = [0; 5];
        let mut map: HashMap<u32, [i32; 5]> = HashMap::new();
        for i in 1..(*nres+1) { // +1 so we can hold the empty value for xmgrace
            map.insert(i, starting_array);
        }

        // this loop actually does not take that long to run.
        println!("Compiling DSSP outputs...");
        for i in 1..(nframes+1) {
            let result_tuple = get_ss_number_dssp(&format!("dssp/snapshot_{}.dat", i)); 
            timeseries_write(result_tuple.0, &i, &mut timeseries_writers, dt, nres); // write results for timeseries
            per_res_calc(result_tuple.1, &edit, &nres, &mut map); // update dictionary for per_res
        }
        for i in 1..(*nres+1) {
            per_res_write(&i, &mut per_res_writers, &nframes, &map); // write results for per_res
        }
    } else if mode == "stride" {

        println!("Compiling STRIDE outputs...");
        // for i in 1..(nframes+1) {
            // let ss_count : [u64; 3] = get_ss_number_stride(&format!("stride/snapshot_{}.dat", i));
            // writeln!(writer_h, "{:>10}       {}", (i as f32)*dt, (ss_count[0] as f32)*(100.0/(*nres as f32))).expect("failed to write H");
            // writeln!(writer_g, "{:>10}       {}", (i as f32)*dt, (ss_count[1] as f32)*(100.0/(*nres as f32))).expect("failed to write G");
            // writeln!(writer_i, "{:>10}       {}", (i as f32)*dt, (ss_count[2] as f32)*(100.0/(*nres as f32))).expect("failed to write I");
        // }
    }
}

// written by chatGPT. its hard coded to 5...
fn add(a: [i32; 5], b: [i32; 5]) -> [i32; 5] {
    let mut z: [i32; 5] = [0, 0, 0, 0, 0];
    for (i, (aval, bval)) in a.iter().zip(&b).enumerate() {
        z[i] = aval + bval;
    }
    z
}

// write new lines to the timeseries results after each frame
fn timeseries_write(ss_count: [u64; 5], frame: &u64, timeseries_writers: &mut Vec<File>, dt: &f32, nres: &u32) {
    writeln!(timeseries_writers.get(0).unwrap(), "{:>10}       {}", (*frame as f32)*dt,
        (ss_count[0] as f32)*(100.0/(*nres as f32))).expect("failed to write B");
    writeln!(timeseries_writers.get(1).unwrap(), "{:>10}       {}", (*frame as f32)*dt,
        (ss_count[1] as f32)*(100.0/(*nres as f32))).expect("failed to write E");
    writeln!(timeseries_writers.get(2).unwrap(), "{:>10}       {}", (*frame as f32)*dt,
        ((ss_count[0] + ss_count[1]) as f32)*(100.0/(*nres as f32))).expect("failed to write B total");
    writeln!(timeseries_writers.get(3).unwrap(), "{:>10}       {}", (*frame as f32)*dt,
        (ss_count[2] as f32)*(100.0/(*nres as f32))).expect("failed to write H");
    writeln!(timeseries_writers.get(4).unwrap(), "{:>10}       {}", (*frame as f32)*dt,
        (ss_count[3] as f32)*(100.0/(*nres as f32))).expect("failed to write G");
    writeln!(timeseries_writers.get(5).unwrap(), "{:>10}       {}", (*frame as f32)*dt,
        (ss_count[4] as f32)*(100.0/(*nres as f32))).expect("failed to write I");
    writeln!(timeseries_writers.get(6).unwrap(), "{:>10}       {}", (*frame as f32)*dt,
        ((ss_count[2] + ss_count[3] + ss_count[4]) as f32)*(100.0/(*nres as f32))).expect("failed to write total");
}

// function used to update the per_res dictionary after each frame
fn per_res_calc(map_result: Option<HashMap<u32, [i32; 5]>>, edit: &bool, nres: &u32, map: &mut HashMap<u32, [i32; 5]>){
    let offset: u32 = if *edit { 1 } else { 0 };
    match map_result {
        Option::Some(x) => {
            for j in (1+offset)..(*nres+1+offset) {
                let new_array : &[i32; 5] = x.get(&j).expect("failed to write result_tuple.1");
                let old_array : &[i32; 5] = map.get(&(j-offset)).expect("failed to read from map");
                map.insert(j-offset, add(*new_array, *old_array)); 
            }
        }
        Option::None    => {panic!("Nothing was being written for the per_res results. Likely this is not your (the user's) fault, but the fault of the person who made this code")}
    }
}

// I could have cleaned this up with a few for loops, but I left it hardcoded so it would be easier
// to visualize what is going on in this function. Hope that helps
fn per_res_write(resn: &u32, per_res_writers: &mut Vec<File>, nframes: &u64, map: &HashMap<u32, [i32; 5]>){
    let b_count : f32 = map.get(resn).expect("failed to get SS count")[0] as f32;
    let e_count : f32 = map.get(resn).expect("failed to get SS count")[1] as f32;
    let h_count : f32 = map.get(resn).expect("failed to get SS count")[2] as f32;
    let g_count : f32 = map.get(resn).expect("failed to get SS count")[3] as f32;
    let i_count : f32 = map.get(resn).expect("failed to get SS count")[4] as f32;

    writeln!(per_res_writers.get(0).unwrap(), "{} {}", resn, b_count*(100.0/(*nframes as f32))).expect("failed to write per res B");
    writeln!(per_res_writers.get(1).unwrap(), "{} {}", resn, e_count*(100.0/(*nframes as f32))).expect("failed to write per res E");
    writeln!(per_res_writers.get(2).unwrap(), "{} {}", resn, (b_count + e_count)*(100.0/(*nframes as f32))).expect("failed to write per res beta");
    writeln!(per_res_writers.get(3).unwrap(), "{} {}", resn, h_count*(100.0/(*nframes as f32))).expect("failed to write per res H");
    writeln!(per_res_writers.get(4).unwrap(), "{} {}", resn, g_count*(100.0/(*nframes as f32))).expect("failed to write per res G");
    writeln!(per_res_writers.get(5).unwrap(), "{} {}", resn, i_count*(100.0/(*nframes as f32))).expect("failed to write per res I");
    writeln!(per_res_writers.get(6).unwrap(), "{} {}", resn, (h_count + g_count + i_count)*(100.0/(*nframes as f32))).expect("failed to write per res helix");
}
