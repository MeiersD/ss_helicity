use std::fs::File;
use std::io::{BufReader, BufRead};

mod psf_consts {
    pub(crate) const LAST_HEADER_LINE: usize = 8;   // the last line number of the header in a .psf file
    pub(crate) const LI_RESN_COL: usize = 20;            // the left index of the column devoted to resn number in a .psf file
    pub(crate) const WIDTH_RESN_COL: usize = 9;           // the width of the column devoted to resn number in a .psf file
    pub(crate) const LI_ATOM_NAME_COL: usize = 38;       // the left index of the column devoted to atom name in a .psf file
    pub(crate) const WIDTH_ATOM_NAME_COL: usize = 9;      // the width of the column devoted to atom name in a .psf file
    pub(crate) const NTERM_CAP_MARKER: &str = "Y";
    pub(crate) const CTERM_CAP_MARKER: &str = "T";
}

// Structure to hold information about the protein from the psf file
#[derive(Debug)]
pub struct Protein {
    psf_path: String,
    nterm_atoms: Vec<String>,
    cterm_atoms: Vec<String>,
    cterm_hydrogens: Vec<String>,
    starting_resn: u32,
    ending_resn_line: usize,
    nres: u32,
}

impl Protein {
    // Constructor
    pub fn new(psf: &String) -> Self {
        Self {
            psf_path: psf.to_string(),
            nterm_atoms: Vec::new(),
            cterm_atoms: Vec::new(),
            cterm_hydrogens: Vec::new(),
            starting_resn: 0,
            ending_resn_line: usize::MAX,
            nres: 0,
        }
    }

    // upon calling, the psf file is scanned and the total number of residues is calculated
    pub fn set_nres(&mut self) {
        self.enumerate_lines(Protein::calculate_nres);       
    }

    // upon calling, the psf file is scanned and based on the atoms present in the capping
    // residues, strings with the atoms names of the cap are added to either the nterm_atoms vector
    // or the cterm_atoms vector respectively
    pub fn set_term_atoms(&mut self) {
        self.enumerate_lines(Protein::parse_line);
    }

    fn enumerate_lines(&mut self, operation: fn(&mut Protein, usize, String)) {
        let file_result = File::open(&self.psf_path);
        let file;
        match file_result { // for those reading this new to rust, File::open returns a data
                            // structure called a result<>. That is, the data we want is wrapped in
                            // the result<> structure. Rust does this to ensure that its developers have
                            // good error handeling. Match is used to unwrap result<>. Thanks Ferris! :)
            Ok(ok_file) => {
                file = ok_file;
            }
            Err(e) => {panic!("Your psf file failed to open. did you remember to get your file path correct?\nReported error: {}\n", e)}
        }
        let reader = BufReader::new(file);
        for (index, line_result) in reader.lines().enumerate() {
            match line_result {
                Ok(line) => {
                    operation(self, index, line); // Does some function passed as a parameter
                }
                Err(e) => {
                    panic!("I just tried to read a new line, but failed at index {}.\nReported error: {}\n", index, e)
                }
            }
            
        }
        return;

    }

    // params: self and line. returns nothing, but sets self.nres to the number of residues in the
    // psf file
    fn calculate_nres(&mut self, index: usize, line: String) {
        match index {
            0..psf_consts::LAST_HEADER_LINE => {
                // This line is part of the header and is skipped
            }
            _ => {
                // if the first line after the header, set self.starting_resn to the resn of that line
                if index == psf_consts::LAST_HEADER_LINE + 1 { 
                    self.starting_resn = Protein::extract_line_resn(line.clone());
                } else if index > self.ending_resn_line {return}
                if Protein::extract_line_resn(line.clone()) == 0 {
                    self.ending_resn_line = index;
                } else if Protein::extract_line_resn(line.clone()) > (self.starting_resn + self.nres).saturating_sub(1) {
                    self.nres += 1; 
                }
            }
        }
    }

    // params: self and line. line is a line from the psf file, which will get parsed here. If the
    // resn of the line is equal to self.nres, we know this resi contains the cterminus, if resn is
    // equal to 1, then the resi must contain the nterminus. This function can handle
    // identification of either drude or charmm capping atom naming conventions
    fn parse_line(&mut self, index: usize, line: String) {
        match index {
            0..psf_consts::LAST_HEADER_LINE => {
                // This line is part of the header and is skipped
            }
            _ => {
                if Protein::extract_line_resn(line.clone()) == 0 {
                    return;
                } else if Protein::extract_line_resn(line.clone()) == self.starting_resn { // if line is a member of
                                                                                    // the first residue:
                    let atom_name: String = Protein::extract_line_atom_name(line.clone());
                    if atom_name.contains(psf_consts::NTERM_CAP_MARKER) {self.nterm_atoms.push(atom_name);}
                } else if (self.starting_resn + self.nres).saturating_sub(1) == Protein::extract_line_resn(line.clone()) {   // if line is a member of
                                                                                    // the last residue:
                    let atom_name: String = Protein::extract_line_atom_name(line.clone());
                    if atom_name.contains(psf_consts::CTERM_CAP_MARKER) {
                        self.cterm_atoms.push(atom_name.clone());
                        if atom_name.get(0..2).expect("parse error") == "HT" {self.cterm_hydrogens.push(atom_name.clone())};
                    }
                }
            }
        }
    }

    // gets the residue number of the current line in the file, returning a u32
    // returns 0 if the line has no residue information
    #[allow(unused_variables)]
    fn extract_line_resn(line: String) -> u32 {
        let resn_str: String = line.chars().skip(psf_consts::LI_RESN_COL).take(psf_consts::WIDTH_RESN_COL).collect();
        match resn_str.trim().parse::<u32>() {
            Ok(v) => v,
            Err(e) => {0} //return 0 if cannot parse
        }
    }

    // gets the atom name of the current line in the file, returning a String
    fn extract_line_atom_name(line: String) -> String {
        let atom_name_str: String = line.chars().skip(psf_consts::LI_ATOM_NAME_COL).take(psf_consts::WIDTH_ATOM_NAME_COL).collect();
        atom_name_str.trim().to_string()
    }
    
    // returns the Vector of nterm atoms
    pub fn nterm_atoms(&self) -> &Vec<String> {&self.nterm_atoms}

    // returns the Vector of cterm atoms
    pub fn cterm_atoms(&self) -> &Vec<String> {&self.cterm_atoms}

    // returns the Vector of the cterm hydrogens
    pub fn cterm_hydrogens(&self) -> &Vec<String> {&self.cterm_hydrogens}

    // returns nres
    pub fn nres(&self) -> &u32 {&self.nres}

    // returns starting_resn
    pub fn starting_resn(&self) -> &u32 {&self.starting_resn}
}
