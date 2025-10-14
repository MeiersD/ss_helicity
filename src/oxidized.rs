/*
 * This file contains the oxidized functions from the old python script.
 * For anyone reading this not familiar with the term oxidized, it means taking 
 * a code snippit or script from another language and converting it into Rust.
 * Get it? We are literally turning things into rust! haha :)
 */

use std::collections::HashMap;
use std::fs::File;
use std::fs;
use std::io::{BufReader, BufRead, BufWriter, Write};
use std::path::Path;
use std::process::Command;
use std::process::Stdio;
use indicatif::{ProgressBar, ProgressStyle};

// Useful global constants for this script
pub mod oxidized_consts {
    pub(crate) const DSSP_NUM_WRITERS: usize = 5;
    pub(crate) const STRIDE_NUM_WRITERS: usize = 7;
    pub(crate) const DUMMY_ATOMS: [&str; 3] = ["CA", "C", "O"];
    pub(crate) const DSSP_SS_TYPES: [&str; DSSP_NUM_WRITERS] = ["B", "E", "H", "G", "I"];
    pub(crate) const STRIDE_SS_TYPES: [&str; STRIDE_NUM_WRITERS] = ["B", "E", "H", "G", "I", "T", "C"];
    pub(crate) const STRIDE_SS_PER_LINE: usize = 50;
}

// Struct to contain all of the important elements of a pdb's atom lines
#[derive(Clone)]
struct PdbLine {
    line_type    : String,
    atom_nr      : String,
    atom_name    : String,
    alt_location : String,
    resname      : String,
    chain_id     : String,
    resnumber    : String,
    codeinsert   : String,
    x_coord      : f32,
    y_coord      : f32,
    z_coord      : f32,
    occupancy    : f32,
    bfac         : f32,
    segid        : String,
    atom_type    : String,
}

// Function to edit the residue number of a pdb file, and add dummy atoms if needed
// old_pdb: path to the original pdb file
// new_pdb: path to the new pdb file
// oldres: the residue number of the cterminal cap in the original pdb
// newres: the residue number to assign to the cterminal cap in the new pdb
// nterm_atoms: vector of strings containing the atom names of the nterminal cap
// cterm_atoms: vector of strings containing the atom names of the cterminal cap
// cterm_hydrogens: vector of strings containing the atom names of the hydrogens in the cterminal cap
// starting_resn: the residue number of the first residue in the peptide in the original pdb
pub(crate) fn edit_pdb_resnumber(old_pdb: &String, new_pdb: &String, oldres: &u32, newres: &u32, nterm_atoms: &Vec<String>, cterm_atoms: &Vec<String>, cterm_hydrogens: &Vec<String>, starting_resn: &i32) {
    // variable to hold the last line read from the pdb file
    let mut last_line : Option<PdbLine> = None;

    // open the old pdb file for reading
    // open the new pdb file for writing
    let old_reader = match File::open(old_pdb) {
        Ok(x)  => BufReader::new(x),
        Err(e) => panic!("Failed to open pdb {}. Your error is: {}\n Enjoy!", old_pdb, e)
    };
    let mut writer = match File::create(new_pdb) {
        Ok(x)  => BufWriter::new(x),
        Err(e) => panic!("Failed to open pdb {}. Your error is: {}\n Enjoy!", new_pdb, e)
    };

    // read the old pdb file line by line
    for line_result in old_reader.lines() {
        match line_result {
            Ok(line) => {
                if line.split_whitespace().next() == Some("ATOM") || line.split_whitespace().next() == Some("HETATM") {
                    // parse the line into a PdbLine struct
                    let mut curr_line = PdbLine {
                        line_type:    line.get(0..6).expect("parse error").to_string(),
                        atom_nr:      line.get(6..11).expect("parse error").to_string(),
                        atom_name:    line.get(12..16).expect("parse error").to_string(),
                        alt_location: line.get(16..17).expect("parse error").to_string(),
                        resname:      line.get(17..20).expect("parse error").to_string(),
                        chain_id:     line.get(21..22).expect("parse error").to_string(),
                        resnumber:    line.get(22..26).expect("parse error").to_string(),
                        codeinsert:   line.get(26..27).expect("parse error").to_string(),
                        x_coord:      line.get(30..38).and_then(|s| s.trim().parse::<f32>().ok()).expect("parse float failed"),
                        y_coord:      line.get(38..46).and_then(|s| s.trim().parse::<f32>().ok()).expect("parse float failed"),
                        z_coord:      line.get(46..54).and_then(|s| s.trim().parse::<f32>().ok()).expect("parse float failed"),
                        occupancy:    line.get(54..60).and_then(|s| s.trim().parse::<f32>().ok()).expect("parse float failed"),
                        bfac:         line.get(60..66).and_then(|s| s.trim().parse::<f32>().ok()).expect("parse float failed"),
                        segid:        line.get(72..76).expect("parse error").to_string(),
                        atom_type:    String::new(),
                    };
                    curr_line.atom_type = format!(" {}", curr_line.atom_name.trim().chars().nth(0).unwrap());

                    // edit the residue number to be relative to the starting residue number
                    curr_line.resnumber = format!("{:>4}", curr_line.resnumber.trim().parse::<i32>().expect("cant parse resnumber")-starting_resn+1);
                    
                    // if the residue number is 1 and the atom name is in the nterm_atoms vector,
                    // change the residue number to 0 and remove the 'Y' from the atom name
                    // if the residue number is oldres and the atom name is in the cterm_atoms vector,
                    // change the residue number to newres and remove the 'T' from the atom name
                    // otherwise, just write the line as is
                    if curr_line.resnumber.trim().parse::<i32>().unwrap() == 1 {
                        if nterm_atoms.contains(&curr_line.atom_name.trim().to_string()) {
                            curr_line.resnumber = format!("{:>4}", curr_line.resnumber.trim().parse::<i32>().expect("cant parse resnumber")-1);
                            if curr_line.atom_name.trim() == "CAY" {
                                curr_line.atom_name = "N".to_string();
                                write_atom_line(&mut writer, &curr_line);
                                curr_line.atom_name = "CAY".to_string();
                            }
                            curr_line.atom_name = curr_line.atom_name.as_str().trim_matches('Y').trim().to_string();
                            write_atom_line(&mut writer, &curr_line);
                            last_line = Some(curr_line.clone());
                        } else {
                            curr_line.atom_name = curr_line.atom_name.trim().to_string();
                            write_atom_line(&mut writer, &curr_line);
                            last_line = Some(curr_line.clone());
                        }
                    } else if curr_line.resnumber.trim().parse::<u32>().unwrap() == *oldres {
                        if cterm_atoms.contains(&curr_line.atom_name.trim().to_string()) {
                            curr_line.atom_name = curr_line.atom_name.trim_matches('T').trim().to_string();
                            if cterm_hydrogens.contains(&curr_line.atom_name) {
                                //curr_line.atom_name = "H".to_string();
                            }
                            curr_line.resnumber = format!("{:>4}", newres);
                            write_atom_line(&mut writer, &curr_line);
                            last_line = Some(curr_line.clone());
                        } else {
                            curr_line.atom_name = curr_line.atom_name.trim().to_string();
                            write_atom_line(&mut writer, &curr_line);
                            last_line = Some(curr_line.clone());
                        }
                    } else {
                        curr_line.atom_name = curr_line.atom_name.trim().to_string();
                        write_atom_line(&mut writer, &curr_line);
                        last_line = Some(curr_line.clone());
                    }
                } else if line.split_whitespace().next() != Some("END") {
                    writeln!(writer, "{}", line).expect("failed to write");
                }
            }
            #[allow(unused_variables)]
            Err(e)   => {}
        }
    }

    // after reading all lines, add dummy atoms if last_line is defined
    match last_line {
        Option::Some(x) => {
            for idx in 0..oxidized_consts::DUMMY_ATOMS.len() {
                let mut dummy_line = x.clone();
                dummy_line.atom_name = oxidized_consts::DUMMY_ATOMS[idx].to_string();
                dummy_line.atom_type = format!(" {}", dummy_line.atom_name.trim().chars().nth(0).expect("Okay, i had trouble seeing the first line"));
                write_atom_line(&mut writer, &dummy_line);
            }
        }
        Option::None => {panic!("No lines were ever defined")}
    }
    // finally, write the TER and END lines
    writeln!(writer, "TER\nEND").expect("failed to write");
}

// Reusable function to write pdb_lines to the end of the file. returns the line written as a
// String
fn write_atom_line<W: Write>(writer: &mut W, pdb_line: &PdbLine) -> String {
    let line = format!("{:>6}{:>5}  {:<3}{:>1}{:<4}{:>1}{:>4}{:>1}   {:8.3}{:8.3}{:8.3}{:6.2}{:6.2}      {:>4}{:>3}", pdb_line.line_type, pdb_line.atom_nr, pdb_line.atom_name, pdb_line.alt_location, pdb_line.resname, pdb_line.chain_id, pdb_line.resnumber, pdb_line.codeinsert, pdb_line.x_coord, pdb_line.y_coord, pdb_line.z_coord, pdb_line.occupancy, pdb_line.bfac, pdb_line.segid, pdb_line.atom_type);
    writeln!(writer, "{}", line).expect("failed to write");
    line
}

// Main function to dump frames from the dcd file, edit them if needed, and run stride/dssp on them
pub fn dump_frames(psf_path: &String, dcd_path: &String, mode: &String, nframes: &u64, nres: &u32, edit: &bool, nterm_atoms: &Vec<String>, cterm_atoms: &Vec<String>, cterm_hydrogens: &Vec<String>, starting_resn: &i32, catdcd_path: &String, dssp_path: &String, stride_path: &String) {

    create_and_remove_dirs(edit, mode);

    // error handling for the .dcd file
    if !Path::new(&format!("{}", dcd_path)).exists() {panic!("Your dcd file does not exist. did you remember to get your file path correct?")}

    // make loading bar
    let pb = ProgressBar::new(*nframes);
    pb.set_style(
        ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} ({eta})")
            .unwrap()
            .progress_chars("#>-"),
    );

    // loop over each frame in the dcd file
    for i in 1..(nframes+1) {
        //println!("Doing frame {} ...", i);
        if !atty::is(atty::Stream::Stdout){println!("doing frame {}", i);}
        pb.set_position((i as u64).saturating_sub(1));

        // Skip catdcd and edit_pdb_resnumber if the dssp or stride snapshot already exists
        if (if *mode=="dssp" {!Path::new(&format!("dssp/snapshot_{}.dat", i)).exists()} else {false}) ||
            (if *mode=="stride" {!Path::new(&format!("stride/snapshot_{}.dat", i)).exists()} else {false}){

            // use catdcd to extract the frame from the dcd file
            Command::new(catdcd_path)
                .args(&["-o", &format!("frames/snapshot_{}.pdb", i), "-otype", "pdb", "-s", psf_path, "-stype", "psf", "-first", &i.to_string(), "-last", &i.to_string(), dcd_path])
                .stdout(Stdio::null())   // like 1>/dev/null
                .status().expect("command failed");
            if !Path::new(&format!("edited/snapshot_{}_edit.pdb", i)).exists() && *edit{
                edit_pdb_resnumber(&format!("frames/snapshot_{}.pdb", i), &format!("edited/snapshot_{}_edit.pdb", i), &nres, &(nres + 1), &nterm_atoms, &cterm_atoms, &cterm_hydrogens, &starting_resn);
                // The format in which edited pdbs are printed causes dssp to error on elements with 4 letter codes: this sed
                // command contains a regular expression to shift all the 4 letter codes to the left by one character, by
                // removing a space ideally the lines which write to the pdb would account for this but the current
                // implementation is much easier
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

        if mode == "stride" {
            if !Path::new(&format!("stride/snapshot_{}.dat", i)).exists() {
                let input: String;
                if *edit {
                    input = format!("edited/snapshot_{}_edit.pdb", i);
                } else {
                    input = format!("frames/snapshot_{}.pdb", i);
                }
                let output = format!("stride/snapshot_{}.dat", i);
                let file = File::create(&output).expect("failed to create output");
                let status = Command::new(stride_path)
                    .arg("-o")
                    .arg(&input)
                    .stdout(Stdio::from(file))
                    .status().expect("command failed");
                assert!(status.success());
            } else {
                //println!("> Skipping STRIDE for frame {}", i);
            }
        } else if mode == "dssp" {
            if !Path::new(&format!("dssp/snapshot_{}.dat", i)).exists() {
                if *edit {
                    Command::new(dssp_path)
                        .args(["-i", &format!("edited/snapshot_{}_edit.pdb", i), "-o", &format!("dssp/snapshot_{}.dat", i)])
                        .status().expect("command failed");
                } else {
                    Command::new(dssp_path)
                        .args(["-i", &format!("frames/snapshot_{}.pdb", i), "-o", &format!("dssp/snapshot_{}.dat", i)])
                        .status().expect("command failed");
                }
            }else{
                //println!("> Skipping DSSP for frame {}", i);
            }
        } 
        // remove the unedited and edited pdb files to save space
        if Path::new(&format!("frames/snapshot_{}.pdb", i)).exists() {
            fs::remove_file(&format!("frames/snapshot_{}.pdb", i)).expect("Failed to remove file");
        }
        if Path::new(&format!("edited/snapshot_{}_edit.pdb", i)).exists() {
            fs::remove_file(&format!("edited/snapshot_{}_edit.pdb", i)).expect("Failed to remove file");
        }
    }
}

// depending upon the mode, calls one of the two helper functions for either stride or dssp
pub(crate) fn get_ss_number(is_dssp: &bool, file_path: &String) -> (Vec<u64>, Option<HashMap<u32, Vec<i32>>>) {
    let reader = match File::open(file_path) {
        Ok(x)  => BufReader::new(x),
        Err(e) => panic!("Failed to open pdb {}. Your error is: {}\n Enjoy!", file_path, e)
    };
    let mut map: Option<HashMap<u32, Vec<i32>>> = None;
    let mut ss_count: Vec<u64> = vec![0; if *is_dssp {oxidized_consts::DSSP_NUM_WRITERS} else {oxidized_consts::STRIDE_NUM_WRITERS}];
    let mut flag: bool = false; //switched to true once # RESIDUE are seen
    let mut flag_line : usize = 0;
    for (line_num, line_result) in reader.lines().enumerate() {
        let line = line_result.unwrap();
        let mut parts_dssp = line.split_whitespace();
        let mut parts_stride = line.split_whitespace();
        if !flag{
            if *is_dssp && parts_dssp.next() == Some("#") && parts_dssp.next() == Some("RESIDUE") || parts_stride.next() == Some("SEQ"){
                flag = true; flag_line = line_num;
            }
        } else {
            if *is_dssp {
                get_ss_number_dssp(&mut map, &line, &line_num, &flag_line, &mut ss_count)
            } else {
                get_ss_number_stride(&mut map, &line, &line_num, &flag_line, &mut ss_count)
            }
        }
    }
    (ss_count, map)
}

// Function to read a dssp output file and return the number of each type of secondary
// structure. called once per frame
fn get_ss_number_dssp(map: &mut Option<HashMap<u32, Vec<i32>>>, line: &String, line_num: &usize, flag_line: &usize, ss_count: &mut Vec<u64>) {
    let mut temp_count : Vec<i32> = vec![0; oxidized_consts::DSSP_NUM_WRITERS];
    let ssline: String = line.chars().skip(16).take(2).collect();
    for (index, ss_type) in oxidized_consts::DSSP_SS_TYPES.iter().copied().enumerate(){
        if ss_type == ssline.trim() {
            ss_count[index] += 1;
            temp_count[index] += 1;
        }
    }
    map.get_or_insert_with(HashMap::new)
        // starting at 1 .. ending at nres+2 (assuming edit = true)
        .insert((line_num - flag_line) as u32, temp_count);
}

// Function to read a stride output file and return the number of each type of secondary
// structure. called once per frame.
// If you are confused about how stride formats its output files, there is a useful figure here:
// doi: 10.1093/nar/gkh429 Fig. 1
fn get_ss_number_stride(map: &mut Option<HashMap<u32, Vec<i32>>>, line: &String, line_num: &usize, flag_line: &usize, ss_count: &mut Vec<u64>) {
    if line.split_whitespace().next() == Some("STR") {
        let resn_offset : usize = ((line_num - flag_line - 1) / 2) * 25;
        let ss_str : String = line.chars().skip(10).take(oxidized_consts::STRIDE_SS_PER_LINE).collect();
        for j in 0..oxidized_consts::STRIDE_SS_PER_LINE {
            let mut temp_count : Vec<i32> = vec![0; oxidized_consts::STRIDE_NUM_WRITERS];
            let curr_char = ss_str.chars().nth(j).unwrap();
            for (index, ss_type) in oxidized_consts::STRIDE_SS_TYPES.iter().copied().enumerate(){
                if ss_type == curr_char.to_string() {
                    ss_count[index] += 1;
                    temp_count[index] += 1;
                }
            }
            map.get_or_insert_with(HashMap::new)
                // starting at 1 .. ending at nres+2 (assuming edit = true)
                .insert((j + 1 + resn_offset) as u32, temp_count);
        }
    }
}



fn create_and_remove_dirs(edit: &bool, mode: &String) {

    if *edit {
        //if Path::new("./edited").exists() { fs::remove_dir_all("./edited").expect("failed to remove ./edited"); }
        if !Path::new("./edited").exists() {fs::create_dir_all("edited").expect("could not create frames dir");}
    }
    if mode == "dssp" {
        //if Path::new("./dssp").exists() { fs::remove_dir_all("./dssp").expect("failed to remove ./dssp"); }   
        if !Path::new("./dssp").exists(){fs::create_dir_all("dssp").expect("could not create frames dir");}
    } 
    if mode == "stride" {
        //if Path::new("./stride").exists() { fs::remove_dir_all("./stride").expect("failed to remove ./stride"); }
        if !Path::new("./stride").exists(){fs::create_dir_all("stride").expect("could not create frames dir");}
    }
    //if Path::new("./frames").exists() { fs::remove_dir_all("./frames").expect("failed to remove ./frames"); }
    if !Path::new("./frames").exists(){fs::create_dir_all("frames").expect("could not create frames dir");}
}

