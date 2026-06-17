/*
 * This file is the controller for writing the results, both for timeseries and per_res. Logic is
 * implemented for dssp and stride, for all secondary structures present in both types of
 * identification algorithms. Some of the methods here use helper functions in write_helpers.rs
 *
 * NOTE: if '--dump no' then write_results() here immedietly runs (see main method for abstracted
 * work flow that the program does).
 *
 * Note: with the function per_res_calc(), there were some overflow issues, and chatGPT nuked it and
 * redid the code for that, so I am only 75% sure how it works. The output is consistant with the
 * python results though.
 */
use std::collections::HashMap;
use std::path::Path;
use std::fs;
use std::fs::File;
use std::io::{Write};
use crate::write_results_helpers::write_helpers;
use crate::pdb_edit_helpers::oxidized_consts::DSSP_NUM_WRITERS;
use crate::pdb_edit_helpers::oxidized_consts::STRIDE_NUM_WRITERS;

// useful constants to be used throughout the file
pub(crate) mod output_letters {
    pub(crate) const DSSP_NUM_WRITER_NAMES : usize = 7;
    pub(crate) const DSSP_TIMESERIES_NAMES : [&str; DSSP_NUM_WRITER_NAMES] = ["B", "E", "B_total", "H", "G", "I", "total"];
    pub(crate) const DSSP_PER_RES_NAMES : [&str; DSSP_NUM_WRITER_NAMES] = ["B", "E", "beta", "H", "G", "I", "helix"];
    pub(crate) const DSSP_HEADERS : [&str; DSSP_NUM_WRITER_NAMES] = ["bridge", "strand", "all_beta", "alpha_helix", "310_helix", "pi_helix", "all_helix"];
    pub(crate) const STRIDE_NUM_WRITER_NAMES : usize = 9;
    pub(crate) const STRIDE_TIMESERIES_NAMES : [&str; STRIDE_NUM_WRITER_NAMES] = ["B", "E", "B_total", "H", "G", "I", "total", "T", "C"];
    pub(crate) const STRIDE_PER_RES_NAMES : [&str; STRIDE_NUM_WRITER_NAMES] = ["B", "E", "beta", "H", "G", "I", "helix", "T", "C"];
    pub(crate) const STRIDE_HEADERS : [&str; STRIDE_NUM_WRITER_NAMES] = ["bridge", "strand", "all_beta", "alpha_helix", "310_helix", "pi_helix", "all_helix", "turn", "coil"];
}

// once all of the frames are available, this writes the results/ folder
// This function is the main controller for writing all types of results to all files.
pub fn write_results(mode: &String, nframes: &u64, nres: &u32, dt: &f32, edit: &bool, path_prefix: &String) {
    // useful bool for inline if statments. I thought this was only possible in JS but apparently
    // rust supports it too. +1 point to rust :)
    let is_dssp = if mode == "dssp" {true} else {false}; // ironically, this is an inline if statmnt

    // make a new results folder if non exists. if one does exist, then it will be overwritten
    if !Path::new("./results_ss_helicity").exists() {fs::create_dir_all("results_ss_helicity").expect("could not create frames dir")}

    // set up the writers shared by both dssp and stride. Writers are how rust is able to modify
    // files, I have two vectors of writers created, one for timeseries and one for per_res results
    let mut timeseries_writers : Vec<File> = Vec::new();
    let mut per_res_writers : Vec<File> = Vec::new();
    for (i, letter) in if is_dssp {output_letters::DSSP_TIMESERIES_NAMES.iter().enumerate()} else {output_letters::STRIDE_TIMESERIES_NAMES.iter().enumerate()} { //The fact that this is legal syntax is insane
        timeseries_writers.push(File::create(&format!("results_ss_helicity/{}_timeseries_{}.csv", mode, letter)).unwrap());
        // header:
        writeln!(timeseries_writers.last().unwrap(), "time_ps,{}", if is_dssp {output_letters::DSSP_HEADERS[i]} else {output_letters::STRIDE_HEADERS[i]}).unwrap();
    }
    for (i, letter) in if is_dssp {output_letters::DSSP_PER_RES_NAMES.iter().enumerate()} else {output_letters::STRIDE_PER_RES_NAMES.iter().enumerate()} { // required slice coersion due to difference in size
        per_res_writers.push(File::create(&format!("results_ss_helicity/per_res_{}_{}.csv", letter, mode)).unwrap());
        // header:
        writeln!(per_res_writers.last().unwrap(), "residue,{}", if is_dssp {output_letters::DSSP_HEADERS[i]} else {output_letters::STRIDE_HEADERS[i]}).unwrap();
    }
    
    // assemble the hashmap holding per_res data
    let num_writers = if is_dssp {DSSP_NUM_WRITERS} else {STRIDE_NUM_WRITERS};
    let starting_vec : Vec<i32> = vec![0; num_writers];
    // let starting_array : [i32; 5] = [0; 5];
    let mut map: HashMap<u32, Vec<i32>> = HashMap::new();
    for i in 1..(*nres+1) { 
        map.insert(i, starting_vec.clone());
    }

    // this loop actually does not take that long to run. It does take 10 min or so if you have
    // 100,000 frames. NOTE: Data used to write the timeseries and per_res are collected at the
    // same time! get_ss_number returns a tuple with timeseries data (element 0) and per_res data
    // (element 1).
    println!("Compiling {} outputs...", if is_dssp {"DSSP"} else {"STRIDE"});
    for i in 1..(nframes+1) {
        let result_tuple = write_helpers::get_ss_number(&is_dssp, &format!("{}{}/snapshot_{}.dat", path_prefix, mode, i)); 
        timeseries_write(result_tuple.0, &i, &mut timeseries_writers, dt, nres, &is_dssp); // write results for timeseries
        per_res_calc(result_tuple.1, &edit, &nres, &mut map); // update dictionary for per_res
    }
    // per_res_write must happen in a seperate for loop, as the percentage of secondary structure
    // can only be calculated once we have all of the time each residue spent in that conformation.
    for i in 1..(*nres+1) {
        per_res_write(&i, &mut per_res_writers, &nframes, &map, &is_dssp); // write results for per_res
    }

    // create an empty row in perres
    // you can comment this in if you want but it really only is useful for graphing on xmgrace
    // xmgrace has a weird spacing thing where it likes an empty column at the end of the data file
    // so i added this function to add one automatically, but its unintuitive and annoying for
    // everyone else so im commenting it out. I could add a flag for it later if needbe. Only adds
    // an empty row to per_res, timeseries has like 100000 datapoints and isnt a bar chart so no
    // need there
    // write_ghost_row(&nres, &is_dssp, &mut per_res_writers);
    
    // Finally, we will delete either the stride or dssp directory depending upon is_dssp
    write_helpers::remove_ss_data(&is_dssp, &path_prefix);
}

// write new lines to the timeseries results after each frame
fn timeseries_write(ss_count: Vec<u64>, frame: &u64, timeseries_writers: &mut Vec<File>, dt: &f32, nres: &u32, is_dssp: &bool) {
    // use higher precision formatting to avoid surprising rounding
    if *is_dssp { // FOR DSSP WRITING
        writeln!(timeseries_writers.get(0).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[0] as f32)*(100.0/(*nres as f32))).expect("failed to write B");
        writeln!(timeseries_writers.get(1).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[1] as f32)*(100.0/(*nres as f32))).expect("failed to write E");
        writeln!(timeseries_writers.get(2).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            ((ss_count[0] + ss_count[1]) as f32)*(100.0/(*nres as f32))).expect("failed to write B total");
        writeln!(timeseries_writers.get(3).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[2] as f32)*(100.0/(*nres as f32))).expect("failed to write H");
        writeln!(timeseries_writers.get(4).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[3] as f32)*(100.0/(*nres as f32))).expect("failed to write G");
        writeln!(timeseries_writers.get(5).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[4] as f32)*(100.0/(*nres as f32))).expect("failed to write I");
        writeln!(timeseries_writers.get(6).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            ((ss_count[2] + ss_count[3] + ss_count[4]) as f32)*(100.0/(*nres as f32))).expect("failed to write total");
    } else { // FOR STRIDE WRITING
        writeln!(timeseries_writers.get(0).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[0] as f32)*(100.0/(*nres as f32))).expect("failed to write B");
        writeln!(timeseries_writers.get(1).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[1] as f32)*(100.0/(*nres as f32))).expect("failed to write E");
        writeln!(timeseries_writers.get(2).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            ((ss_count[0] + ss_count[1]) as f32)*(100.0/(*nres as f32))).expect("failed to write B total");
        writeln!(timeseries_writers.get(3).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[2] as f32)*(100.0/(*nres as f32))).expect("failed to write H");
        writeln!(timeseries_writers.get(4).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[3] as f32)*(100.0/(*nres as f32))).expect("failed to write G");
        writeln!(timeseries_writers.get(5).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[4] as f32)*(100.0/(*nres as f32))).expect("failed to write I");
        writeln!(timeseries_writers.get(6).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            ((ss_count[2] + ss_count[3] + ss_count[4]) as f32)*(100.0/(*nres as f32))).expect("failed to write total");
        writeln!(timeseries_writers.get(7).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[5] as f32)*(100.0/(*nres as f32))).expect("failed to write T");
        writeln!(timeseries_writers.get(8).unwrap(), "{:>10.4},      {:.4}", (*frame as f32)*dt,
            (ss_count[6] as f32)*(100.0/(*nres as f32))).expect("failed to write C");
    }
    
}

// function used to update the per_res dictionary after each frame
// made more robust: iterate over the keys present in the per-res map returned by get_ss_number,
// normalize indices using `edit` when necessary, and update the running totals in-place.
// this avoids off-by-one indexing mistakes and protects against unexpected vector length mismatches.
fn per_res_calc(map_result: Option<HashMap<u32, Vec<i32>>>, edit: &bool, nres: &u32, map: &mut HashMap<u32, Vec<i32>>){
    match map_result {
        Option::Some(x) => {
            for (k, new_vec) in x.into_iter() {
                // normalize index according to `edit` flag; if edit==true the incoming map is shifted by +1
                let target = if *edit { k.saturating_sub(1) } else { k };
                if target == 0 || target > *nres { continue; } // skip out-of-range indices
                if let Some(old_vec) = map.get_mut(&target) {
                    let min_len = std::cmp::min(old_vec.len(), new_vec.len());
                    for i in 0..min_len {
                        old_vec[i] = old_vec[i].saturating_add(new_vec[i]);
                    }
                    // if new_vec has extra entries, append them so counts remain consistent
                    if new_vec.len() > old_vec.len() {
                        old_vec.extend_from_slice(&new_vec[old_vec.len()..]);
                    }
                } else {
                    // If the target is missing, insert a clone (defensive)
                    map.insert(target, new_vec.clone());
                }
            }
        }
        Option::None => {
            panic!("Nothing was being written for the per_res results. Likely this is not your (the user's) fault, but the fault of the person who made this code")
        }
    }
}

// write per-res results. Use f64 and explicit formatting to avoid surprising rounding/precision issues.
fn per_res_write(resn: &u32, per_res_writers: &mut Vec<File>, nframes: &u64, map: &HashMap<u32, Vec<i32>>, is_dssp: &bool){
    let nframes_f = *nframes as f64;
    if *is_dssp { // FOR DSSP WRITING
        let counts = map.get(resn).expect("failed to get SS count");
        let b_count = counts.get(0).copied().unwrap_or(0) as f64;
        let e_count = counts.get(1).copied().unwrap_or(0) as f64;
        let h_count = counts.get(2).copied().unwrap_or(0) as f64;
        let g_count = counts.get(3).copied().unwrap_or(0) as f64;
        let i_count = counts.get(4).copied().unwrap_or(0) as f64;

        writeln!(per_res_writers.get(0).unwrap(), "{},{:.4}", resn, b_count*(100.0/nframes_f)).expect("failed to write per res B");
        writeln!(per_res_writers.get(1).unwrap(), "{},{:.4}", resn, e_count*(100.0/nframes_f)).expect("failed to write per res E");
        writeln!(per_res_writers.get(2).unwrap(), "{},{:.4}", resn, (b_count + e_count)*(100.0/nframes_f)).expect("failed to write per res beta");
        writeln!(per_res_writers.get(3).unwrap(), "{},{:.4}", resn, h_count*(100.0/nframes_f)).expect("failed to write per res H");
        writeln!(per_res_writers.get(4).unwrap(), "{},{:.4}", resn, g_count*(100.0/nframes_f)).expect("failed to write per res G");
        writeln!(per_res_writers.get(5).unwrap(), "{},{:.4}", resn, i_count*(100.0/nframes_f)).expect("failed to write per res I");
        writeln!(per_res_writers.get(6).unwrap(), "{},{:.4}", resn, (h_count + g_count + i_count)*(100.0/nframes_f)).expect("failed to write per res helix");
    } else { // FOR STRIDE WRITING
        let counts = map.get(resn).expect("failed to get SS count");
        let b_count = counts.get(0).copied().unwrap_or(0) as f64;
        let e_count = counts.get(1).copied().unwrap_or(0) as f64;
        let h_count = counts.get(2).copied().unwrap_or(0) as f64;
        let g_count = counts.get(3).copied().unwrap_or(0) as f64;
        let i_count = counts.get(4).copied().unwrap_or(0) as f64;
        let t_count = counts.get(5).copied().unwrap_or(0) as f64;
        let c_count = counts.get(6).copied().unwrap_or(0) as f64;

        writeln!(per_res_writers.get(0).unwrap(), "{},{:.4}", resn, b_count*(100.0/nframes_f)).expect("failed to write per res B");
        writeln!(per_res_writers.get(1).unwrap(), "{},{:.4}", resn, e_count*(100.0/nframes_f)).expect("failed to write per res E");
        writeln!(per_res_writers.get(2).unwrap(), "{},{:.4}", resn, (b_count + e_count)*(100.0/nframes_f)).expect("failed to write per res beta");
        writeln!(per_res_writers.get(3).unwrap(), "{},{:.4}", resn, h_count*(100.0/nframes_f)).expect("failed to write per res H");
        writeln!(per_res_writers.get(4).unwrap(), "{},{:.4}", resn, g_count*(100.0/nframes_f)).expect("failed to write per res G");
        writeln!(per_res_writers.get(5).unwrap(), "{},{:.4}", resn, i_count*(100.0/nframes_f)).expect("failed to write per res I");
        writeln!(per_res_writers.get(6).unwrap(), "{},{:.4}", resn, (h_count + g_count + i_count)*(100.0/nframes_f)).expect("failed to write per res helix");
        writeln!(per_res_writers.get(7).unwrap(), "{},{:.4}", resn, t_count*(100.0/nframes_f)).expect("failed to write per res T");
        writeln!(per_res_writers.get(8).unwrap(), "{},{:.4}", resn, c_count*(100.0/nframes_f)).expect("failed to write per res C");
    }
}

// adds a dummy row for each residue.
#[allow(dead_code)]
fn write_ghost_row(nres: &u32, is_dssp: &bool, per_res_writers: &mut Vec<File>) {
    let ghost_idx = nres+1;
    if *is_dssp {
        writeln!(per_res_writers.get(0).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(1).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(2).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(3).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(4).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(5).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(6).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
    } else {
        writeln!(per_res_writers.get(0).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(1).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(2).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(3).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(4).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(5).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(6).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(7).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
        writeln!(per_res_writers.get(8).unwrap(), "{},{:.4}", ghost_idx, 0).unwrap();
    }
}
