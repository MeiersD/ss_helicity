/*
 * This file contains the oxidized functions from the old python script.
 * For anyone reading this not familiar with the term oxidized, it means taking 
 * a code snippit or script from another language and converting it into Rust.
 * Get it? We are literally turning things into rust! haha :)
 */

use std::path::Path;
use std::process::Command;
use crate::pdb_edit_helpers::oxidized_helpers;



// Main function to dump frames from the dcd file, edit them if needed, and run stride/dssp on them
pub fn dump_frames(psf_path: &String, dcd_path: &String, mode: &String, nframes: &u64, nres: &u32, edit: &bool, nterm_atoms: &Vec<String>, cterm_atoms: &Vec<String>, cterm_hydrogens: &Vec<String>, starting_resn: &i32, catdcd_path: &String, dssp_path: &String, stride_path: &String) {

    oxidized_helpers::create_and_remove_dirs(edit, mode);
    let pb = oxidized_helpers::make_progress_bar(nframes);

    // loop over each frame in the dcd file
    for i in 1..(nframes+1) {
        if !atty::is(atty::Stream::Stdout){println!("doing frame {}", i);} // for SLURM progress
        pb.set_position((i as u64).saturating_sub(1)); // for progress bar visible on console

        // If we dont already have a stride or dssp snapshot for this frame, run catdcd and edit
        // the file to prepare for secondary structure (ssid) calling
        if (if *mode=="dssp" {!Path::new(&format!("dssp/snapshot_{}.dat", i)).exists()} else {false}) ||
            (if *mode=="stride" {!Path::new(&format!("stride/snapshot_{}.dat", i)).exists()} else {false}){
            clean_ssid_inputs(catdcd_path, psf_path, dcd_path, i, edit, nres, nterm_atoms, cterm_atoms, cterm_hydrogens, starting_resn);
        }

        // Identify secondary structure using either edited/snapshots or frames/snapshots 
        if mode == "stride" { // call secondary structure for stride:
            oxidized_helpers::run_stride(stride_path, edit, i);
        } else if mode == "dssp" { // call secondary structure for dssp
            oxidized_helpers::run_dssp(dssp_path, edit, i);
        } 

        // remove the unedited and edited pdb files to save space
        oxidized_helpers::rm_curr_snapshots(i);
        
    }
    // remove the edited and frames directory
    oxidized_helpers::rm_empty_dirs(edit);
}


// modifies edited/ if --edit 'y' and modifies frames/ if not. This allows ssid (secondary
    // structure identification) calls to detect the capping residues if needed, and read in the PDB
    // snapshots correctly
    fn clean_ssid_inputs(catdcd_path: &String, psf_path: &String, dcd_path: &String, i: u64, edit: &bool, nres: &u32, nterm_atoms: &Vec<String>, cterm_atoms: &Vec<String>, cterm_hydrogens: &Vec<String>, starting_resn: &i32) {
        // use catdcd to extract the frame from the dcd file
        oxidized_helpers::catdcd_command(catdcd_path, psf_path, dcd_path, i);

        if !Path::new(&format!("edited/snapshot_{}_edit.pdb", i)).exists() && *edit{
            let frames_snapshot : &String = &format!("frames/snapshot_{}.pdb", i);
            let edited_snapshot : &String = &format!("edited/snapshot_{}_edit.pdb", i);
            oxidized_helpers::edit_pdb_resnumber(frames_snapshot, edited_snapshot, &nres, &(nres + 1), &nterm_atoms, &cterm_atoms, &cterm_hydrogens, &starting_resn);
            Command::new("sed")
                .args(&["-i", "/^.\\{16\\} /! s/^\\(.\\{12\\}\\) /\\1/", &format!("edited/snapshot_{}_edit.pdb", i)])
                .status().expect("command failed");
        } else {
            // if we do not edit the capping atoms, we still have to do the annoying sed command as
            // mentioned above. this was not done in the original python script, and my testing has
            // led me to believe it was broken there. These sed commands should fix it.
            Command::new("sed")
                .args(&["-r", "-i", "-e", "s/^(.{14}) (.)/\\1\\2 /", &format!("frames/snapshot_{}.pdb", i), ])
                .status().expect("sed failed");

            Command::new("sed")
                .args(&["-r", "-i", "-e", "s/^(.{13}) (.)/\\1\\2 /", "-e", "s/^(.{14}) (.)/\\1\\2 /", &format!("frames/snapshot_{}.pdb", i), ])
                .status().expect("sed failed");
        }
    }

