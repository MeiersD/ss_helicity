use std::collections::HashMap;
use std::path::Path;
use std::fs;
use std::fs::File;
use std::io::{Write};
use crate::write_helpers::write_helpers;
use crate::oxidized_helpers::oxidized_consts::DSSP_NUM_WRITERS;
use crate::oxidized_helpers::oxidized_consts::STRIDE_NUM_WRITERS;

// useful constants to be used throughout the file
pub(crate) mod output_letters {
    pub(crate) const DSSP_NUM_WRITER_NAMES : usize = 7;
    pub(crate) const DSSP_TIMESERIES_NAMES : [&str; DSSP_NUM_WRITER_NAMES] = ["B", "E", "B_total", "H", "G", "I", "total"];
    pub(crate) const DSSP_PER_RES_NAMES : [&str; DSSP_NUM_WRITER_NAMES] = ["B", "E", "beta", "H", "G", "I", "helix"];
    pub(crate) const DSSP_TIMESERIES_HEADERS : [&str; DSSP_NUM_WRITER_NAMES] = ["BRIDGE", "STRAND", "ALLBETA", "HELIX", "310HELIX", "PIHELIX", "ALLHELIX"];
    pub(crate) const STRIDE_NUM_WRITER_NAMES : usize = 9;
    pub(crate) const STRIDE_TIMESERIES_NAMES : [&str; STRIDE_NUM_WRITER_NAMES] = ["B", "E", "B_total", "H", "G", "I", "total", "T", "C"];
    pub(crate) const STRIDE_PER_RES_NAMES : [&str; STRIDE_NUM_WRITER_NAMES] = ["B", "E", "beta", "H", "G", "I", "helix", "T", "C"];
    pub(crate) const STRIDE_TIMESERIES_HEADERS : [&str; STRIDE_NUM_WRITER_NAMES] = ["BRIDGE", "STRAND", "ALLBETA", "HELIX", "310HELIX", "PIHELIX", "ALLHELIX", "TURN", "COIL"];
}

// once all of the frames are available, this writes the results/ folder
pub fn write_results(mode: &String, nframes: &u64, nres: &u32, dt: &f32, edit: &bool) {
    // useful bool for inline if statments. I thought this was only possible in JS but apparently
    // rust supports it too. +1 point to rust :)
    let is_dssp = if mode == "dssp" {true} else {false}; // ironically, this is an inline if statmnt

    // make a new results folder if non exists. if one does exist, then it will be overwritten
    if !Path::new("./results").exists() {fs::create_dir_all("results").expect("could not create frames dir")}

    // set up the writers shared by both dssp and stride. Writers are how rust is able to modify
    // files, I have two vectors of writers created, one for timeseries and one for per_res results
    let mut timeseries_writers : Vec<File> = Vec::new();
    let mut per_res_writers : Vec<File> = Vec::new();
    for (i, letter) in if is_dssp {output_letters::DSSP_TIMESERIES_NAMES.iter().enumerate()} else {output_letters::STRIDE_TIMESERIES_NAMES.iter().enumerate()} { //The fact that this is legal syntax is insane
        timeseries_writers.push(File::create(&format!("results/{}_timeseries_{}.dat", mode, letter)).unwrap());
        writeln!(timeseries_writers.last().unwrap(), "# TIME         {}", if is_dssp {output_letters::DSSP_TIMESERIES_HEADERS[i]} else {output_letters::STRIDE_TIMESERIES_HEADERS[i]}).unwrap();
    }
    for letter in if is_dssp {&output_letters::DSSP_PER_RES_NAMES[..]} else {&output_letters::STRIDE_PER_RES_NAMES[..]} { // required slice coersion due to difference in size
        per_res_writers.push(File::create(&format!("results/per_res_{}_{}.dat", letter, mode)).unwrap());
    }
    
    // assemble the hashmap holding per_res data
    let num_writers = if is_dssp {DSSP_NUM_WRITERS} else {STRIDE_NUM_WRITERS};
    let starting_vec : Vec<i32> = vec![0; num_writers];
    // let starting_array : [i32; 5] = [0; 5];
    let mut map: HashMap<u32, Vec<i32>> = HashMap::new();
    for i in 1..(*nres+1) { 
        map.insert(i, starting_vec.clone());
    }

    // this loop actually does not take that long to run.
    println!("Compiling {} outputs...", if is_dssp {"DSSP"} else {"STRIDE"});
    for i in 1..(nframes+1) {
        let result_tuple = write_helpers::get_ss_number(&is_dssp, &format!("{}/snapshot_{}.dat",mode, i)); 
        timeseries_write(result_tuple.0, &i, &mut timeseries_writers, dt, nres, &is_dssp); // write results for timeseries
        per_res_calc(result_tuple.1, &edit, &nres, &mut map); // update dictionary for per_res
    }
    for i in 1..(*nres+1) {
        per_res_write(&i, &mut per_res_writers, &nframes, &map, &is_dssp); // write results for per_res
    }
}

// add two vectors of the same size, element wise. Written by chatGPT
fn add(a: &Vec<i32>, b: &Vec<i32>) -> Vec<i32> {
    let mut c : Vec<i32> = vec![0; a.len()];
    for i in 0..a.len() {
        c[i] = a[i] + b[i];
    }
    c
}

// write new lines to the timeseries results after each frame
fn timeseries_write(ss_count: Vec<u64>, frame: &u64, timeseries_writers: &mut Vec<File>, dt: &f32, nres: &u32, is_dssp: &bool) {

    if *is_dssp {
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
    } else {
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
        writeln!(timeseries_writers.get(7).unwrap(), "{:>10}       {}", (*frame as f32)*dt,
            (ss_count[5] as f32)*(100.0/(*nres as f32))).expect("failed to write T");
        writeln!(timeseries_writers.get(8).unwrap(), "{:>10}       {}", (*frame as f32)*dt,
            (ss_count[6] as f32)*(100.0/(*nres as f32))).expect("failed to write C");
    }
    
}

// function used to update the per_res dictionary after each frame
fn per_res_calc(map_result: Option<HashMap<u32, Vec<i32>>>, edit: &bool, nres: &u32, map: &mut HashMap<u32, Vec<i32>>){
    let offset: u32 = if *edit { 1 } else { 0 };
    match map_result {
        Option::Some(x) => {
            for j in (1+offset)..(*nres+1+offset) {
                let new_array : &Vec<i32> = x.get(&j).expect("failed to write result_tuple.1");
                let old_array : &Vec<i32> = map.get(&(j-offset)).expect("failed to read from map");
                map.insert(j-offset, add(new_array, old_array)); 
            }
        }
        Option::None    => {panic!("Nothing was being written for the per_res results. Likely this is not your (the user's) fault, but the fault of the person who made this code")}
    }
}

// I could have cleaned this up with a few for loops, but I left it hardcoded so it would be easier
// to visualize what is going on in this function. Hope that helps (I definitly couln't not be
// bothered to make this good code)
fn per_res_write(resn: &u32, per_res_writers: &mut Vec<File>, nframes: &u64, map: &HashMap<u32, Vec<i32>>, is_dssp: &bool){
    if *is_dssp {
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
    } else {
        let b_count : f32 = map.get(resn).expect("failed to get SS count")[0] as f32;
        let e_count : f32 = map.get(resn).expect("failed to get SS count")[1] as f32;
        let h_count : f32 = map.get(resn).expect("failed to get SS count")[2] as f32;
        let g_count : f32 = map.get(resn).expect("failed to get SS count")[3] as f32;
        let i_count : f32 = map.get(resn).expect("failed to get SS count")[4] as f32;
        let t_count : f32 = map.get(resn).expect("failed to get SS count")[5] as f32;
        let c_count : f32 = map.get(resn).expect("failed to get SS count")[6] as f32;

        writeln!(per_res_writers.get(0).unwrap(), "{} {}", resn, b_count*(100.0/(*nframes as f32))).expect("failed to write per res B");
        writeln!(per_res_writers.get(1).unwrap(), "{} {}", resn, e_count*(100.0/(*nframes as f32))).expect("failed to write per res E");
        writeln!(per_res_writers.get(2).unwrap(), "{} {}", resn, (b_count + e_count)*(100.0/(*nframes as f32))).expect("failed to write per res beta");
        writeln!(per_res_writers.get(3).unwrap(), "{} {}", resn, h_count*(100.0/(*nframes as f32))).expect("failed to write per res H");
        writeln!(per_res_writers.get(4).unwrap(), "{} {}", resn, g_count*(100.0/(*nframes as f32))).expect("failed to write per res G");
        writeln!(per_res_writers.get(5).unwrap(), "{} {}", resn, i_count*(100.0/(*nframes as f32))).expect("failed to write per res I");
        writeln!(per_res_writers.get(6).unwrap(), "{} {}", resn, (h_count + g_count + i_count)*(100.0/(*nframes as f32))).expect("failed to write per res helix");
        writeln!(per_res_writers.get(7).unwrap(), "{} {}", resn, t_count*(100.0/(*nframes as f32))).expect("failed to write per res T");
        writeln!(per_res_writers.get(8).unwrap(), "{} {}", resn, c_count*(100.0/(*nframes as f32))).expect("failed to write per res C");
    }
}
