// Struct to contain all of the important elements of a pdb's atom lines used specifically for the
// edit edit_pdb_resnumber function
#[derive(Clone)]
pub(crate) struct PdbLine {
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

// Useful global constants for this script
pub mod oxidized_consts {
    pub(crate) const DSSP_NUM_WRITERS: usize = 5;
    pub(crate) const STRIDE_NUM_WRITERS: usize = 7;
    pub(crate) const DUMMY_ATOMS: [&str; 3] = ["CA", "C", "O"];
    pub(crate) const DSSP_SS_TYPES: [&str; DSSP_NUM_WRITERS] = ["B", "E", "H", "G", "I"];
    pub(crate) const STRIDE_SS_TYPES: [&str; STRIDE_NUM_WRITERS] = ["B", "E", "H", "G", "I", "T", "C"];
    pub(crate) const STRIDE_SS_PER_LINE: usize = 50;
}

pub(crate) mod oxidized_helpers {
    use std::fs::File;
    use std::fs;
    use std::path::Path;
    use std::process::Command;
    use std::process::Stdio;
    use indicatif::{ProgressBar, ProgressStyle};
    use std::io::{BufReader, BufRead, BufWriter, Write};
    use crate::pdb_edit_helpers::PdbLine;
    use crate::pdb_edit_helpers::oxidized_consts;


    pub fn create_and_remove_dirs(edit: &bool, mode: &String, path_prefix: &str) {

        if *edit {
            //if Path::new("./edited").exists() { fs::remove_dir_all("./edited").expect("failed to remove ./edited"); }
            if !Path::new(&format!("{}edited", path_prefix)).exists() {fs::create_dir_all(&format!("{}edited", path_prefix)).expect("could not create edited dir");}
        }
        if mode == "dssp" {
            //if Path::new("./dssp").exists() { fs::remove_dir_all("./dssp").expect("failed to remove ./dssp"); }   
            if !Path::new(&format!("{}dssp", path_prefix)).exists(){fs::create_dir_all(&format!("{}dssp", path_prefix)).expect("could not create dssp dir");}
        } 
        if mode == "stride" {
            //if Path::new("./stride").exists() { fs::remove_dir_all("./stride").expect("failed to remove ./stride"); }
            if !Path::new(&format!("{}stride", path_prefix)).exists(){fs::create_dir_all(&format!("{}stride", path_prefix)).expect("could not create stride dir");}
        }
        //if Path::new("./frames").exists() { fs::remove_dir_all("./frames").expect("failed to remove ./frames"); }
        if !Path::new(&format!("{}frames", path_prefix)).exists(){fs::create_dir_all(&format!("{}frames", path_prefix)).expect("could not create frames dir");}
    }

    

    // Command to create the frame
    pub fn catdcd_command(catdcd_path: &String, psf_path: &String, dcd_path: &String, i: u64, path_prefix: &str) {
        Command::new(catdcd_path)
            .args(&["-o", &format!("{}frames/snapshot_{}.pdb", path_prefix, i), "-otype", "pdb", "-s", psf_path, "-stype", "psf", "-first", &i.to_string(), "-last", &i.to_string(), dcd_path])
            .stdout(Stdio::null())   // like 1>/dev/null
            .status().expect("command failed");
    }

    

    pub fn make_progress_bar(nframes: &u64) -> ProgressBar {
        let pb = ProgressBar::new(*nframes);
        pb.set_style(
            ProgressStyle::default_bar()
                .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} ({eta})")
                .unwrap()
                .progress_chars("#>-"),
        );
        pb
    }


    // Skips if there is already a snapshot, otherwise runs dssp on edited or frames depending on
    // if the user wants to add capping residues
    // This is slightly more complicated than stride because different versions of dssp have
    // different commandline args
    pub fn run_dssp(dssp_path: &String, edit: &bool, i: u64, path_prefix: &str) {
        let input : &str = if *edit {
            &format!("{}edited/snapshot_{}_edit.pdb", path_prefix, i)
        } else {
            &format!("{}frames/snapshot_{}.pdb", path_prefix, i)
        };
        if !Path::new(&format!("{}dssp/snapshot_{}.dat", path_prefix, i)).exists() {
            // get the version of dssp. the command is different depending on the version. Sigh...
            //
            // Get DSSP version
            let output = Command::new(dssp_path)
                .arg("--version")
                .output()
                .expect("Failed to execute command");
            let version_output = String::from_utf8_lossy(&output.stdout).trim().to_string();
            
            let version = version_output.split_whitespace().nth(2).unwrap();
            let primary_version_str = version.split('.').next().unwrap();
            let primary_version = primary_version_str.parse::<u8>().unwrap();
            if primary_version < 4 { // Command for versions before 4.0.0 (ARC) I have no
                                     // idea if version 3.x.x uses the same syntax as 2.x.x or
                                     // 4.x.x, I could not find any info about it online
                Command::new(dssp_path)
                    .args(["-i", &input, "-o", &format!("{}dssp/snapshot_{}.dat", path_prefix, i)])
                    .status().expect("DSSP failed to execute on version < 3 syntax");
            } else { // Command for newer versions (workstation?)
                // delet the second-to-last character in each line with sed
                Command::new("sed")
                    .args(&["-i", "s/ \\(.\\)$/\\1/", input])
                    .status().expect("Failed to execute sed command to remove last character from each line");
                Command::new(dssp_path)
                    .args(["--output-format", "dssp", input, &format!("{}dssp/snapshot_{}.dat", path_prefix, i)])
                    .stdout(std::process::Stdio::null())
                    .stderr(std::process::Stdio::null())
                    .status().expect("DSSP failed to execute on version >= 3 syntax");
            }
        }
        if !Path::new(&format!("{}dssp/snapshot_{}.dat", path_prefix, i)).exists() {
            panic!("DSSP failed do make a new file titled: \"dssp/snapshot_{}.dat\"", i);
        }
    }

    // Skips if there is already a snapshot, otherwise runs stride on edited or frames depending on
    // if the user wants to add capping residues
    pub fn run_stride(stride_path: &String, edit: &bool, i: u64, path_prefix: &str) {
        let input : &str = if *edit {
            &format!("{}edited/snapshot_{}_edit.pdb", path_prefix, i)
        } else {
            &format!("{}frames/snapshot_{}.pdb", path_prefix, i)
        };
        if !Path::new(&format!("{}stride/snapshot_{}.dat", path_prefix, i)).exists() {
            let output = format!("{}stride/snapshot_{}.dat", path_prefix, i);
            let file = File::create(&output).expect("failed to create output");
            let status = Command::new(stride_path)
                .arg("-o")
                .arg(&input)
                .stdout(Stdio::from(file))
                .status().expect("command failed");
            assert!(status.success());
        }
        if !Path::new(&format!("{}stride/snapshot_{}.dat", path_prefix, i)).exists() {
            panic!("STRIDE failed do make a new file titled: \"{}stride/snapshot_{}.dat\"", path_prefix, i);
        }
    }

    // This is used to delete the snapshots for the current frame being used.
    pub fn rm_curr_snapshots(i: u64, path_prefix: &str){
        if Path::new(&format!("{}frames/snapshot_{}.pdb", i, path_prefix)).exists() {
            fs::remove_file(&format!("{}frames/snapshot_{}.pdb", i, path_prefix)).expect("Failed to remove file");
        }
        if Path::new(&format!("{}edited/snapshot_{}_edit.pdb", i, path_prefix)).exists() {
            fs::remove_file(&format!("{}edited/snapshot_{}_edit.pdb", i, path_prefix)).expect("Failed to remove file");
        }
    }

    pub fn rm_empty_dirs(edit: &bool, path_prefix: &str) {
        fs::remove_dir_all(&format!("{}frames", path_prefix)).expect(&format!("I had trouble removing the frames folder"));
        if *edit {
            fs::remove_dir_all(&format!("{}edited", path_prefix)).expect(&format!("I had trouble removing the edited folder"));
        }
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
            let line = line_result.unwrap();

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


}
