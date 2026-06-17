use std::time::Instant;
use std::path::Path;
use std::process::Command;
use clap::Parser;
use ss_helicity::pdb_edit::dump_frames;
use ss_helicity::pdb_edit::get_path_prefix;
use ss_helicity::psf::Psf;
use ss_helicity::write_results::write_results;
use ss_helicity::paths::paths::DSSP_PATH;
use ss_helicity::paths::paths::CATDCD_PATH;
use ss_helicity::paths::paths::STRIDE_PATH;

#[derive(Parser, Debug, Clone)]
#[command(version, about, long_about = None)]
struct Args {
    /// Path of the psf file
    #[arg(short, long, help = "Topology file in XPLOR format (.psf)")]
    psf: String,

    /// Path of the dcd file
    #[arg(short, long, help = "Trajectory file (.dcd)")]
    dcd: String,

    /// Number of frames in the dcd
    #[arg(long, help = "Optional arg specifying the length to number of frames to analyze from the .dcd. Defualts to number of frames in .dcd. Panics if nframes is greater than available in dcd.")]
    nframes: Option<u64>,

    /// number of residues in the peptide
    #[arg(long, help = "Optional arg specifying the residue count. Defaults to the nres in the psf")]
    nres: Option<u32>,

    /// mode
    #[arg(long, help = "Optional arg: Type of ss identification, either Stride or DSSP. Case insensitive. Defaults to 'dssp'")]
    mode: Option<String>,

    /// boolean for editing the caps
    #[arg(long, help = "Optional arg: Pass y(es) to edit the capping residues, n(o) to keep pdbs exactly the same. Defaults to 'y'")]
    edit: Option<String>,

    /// Optional dt
    #[arg(long, help = "Optional arg specifying the timestep in picoseconds. Defaults to 10 ps")]
    dt: Option<f32>,

    /// Optional dump
    #[arg(long, help = "Optional arg: Pass y(es) to run dump_frames(). dump_frames is the main workhorse of ss_helicity. It's job is to run catdcd on every frame and modify each snapshot (if edit flag). The only time this should be 'n' is if you want to rewrite the results files for some reason. Defaults to 'y'. Protip: You should never have this be 'n'. I really ought to delete this flag.")]
    dump: Option<String>,

    /// Optional CATDCD PATH
    #[arg(long, help = "Optional arg: path to your catdcd binary. THIS IS NOT OPTIONAL WHEN NOT ON ARC OR IF NOT IN $PATH! Defaults to the shared cluster path or $PATH. On you local machine, if catdcd is in your $PATH already, you can just use '--catdcd catdcd'")]
    catdcd: Option<String>,

    /// Optional DSSP PATH
    #[arg(long, help = "Optional arg: path to your dssp binary. THIS IS NOT OPTIONAL WHEN NOT ON ARC OR IF NOT IN $PATH! Defaults to the shared cluster path or $PATH. On you local machine, if dssp is in your $PATH already, you can just use '--dssp dssp'")]
    dssp: Option<String>,

    /// Optional STRIDE PATH
    #[arg(long, help = "Optional arg: path to your stride binary. THIS IS NOT OPTIONAL WHEN NOT ON ARC OR IF NOT IN $PATH! Defaults to the shared cluster path or $PATH. On you local machine, if stride is in your $PATH already, you can just use '--stride stride'")]
    stride: Option<String>,
}

// seperate structure for after cleaning argument data
pub struct CleanArgs {
    psf_path: String,
    dcd_path: String,
    mode: String,
    nframes: u64,
    nres: u32,
    edit: bool,
    dt: f32,
    dump: bool,
    catdcd_path: String,
    dssp_path: String,
    stride_path: String,
}

fn main() {
    // Start timer
    let start = Instant::now();

    // This function sets up args as a struct with properties equal to the flags. 
    // (e.g. if --psf "my/psf/path.psf" then ars.psf = "my/psf/path.psf")
    let args = Args::parse();

    // This creates a Psf object. The Psf object has useful methods for
    // extracting the atom names for the capping residues, among other things. Useful stuff like
    // a vector of atom names 
    let mut psf = Psf::new(&args.psf);
    
    // calculates nres based on the number of residues in the psf file
    psf.set_nres();

    // reads the psf file to find the names of the capping atoms
    psf.set_term_atoms(); 

    // clean the arguments, and store them in a new data structure
    let clean_args : CleanArgs = clean_args(&args, psf.nres()); 

    let path_prefix = get_path_prefix(); 
/*##########################################*/
//# Dump frames (uncomment this if you want.)
//^ this was a comment in the original python script. I have a few thoughts on it. Obviously you
//will never comment this out; you would just use the --dump flag. Second of all; "dump_frames" is
//a terrible name. It doesnt really describe what this does. "dump_frames" basically pulls every
//frame from the dcd file as a pdb via catdcd. dump frames also preforms the necissary pdb
//modifications and cleaning required for the rest of the script to work, including the addition of
//dummy residues via the edit flag. The only time --dump should not be used is when you already
//have a directory full of frames (like a directory full of 100,000 pdb files), which obviously
//will never be relevant.
    if clean_args.dump {
        dump_frames(&clean_args.psf_path, &clean_args.dcd_path, &clean_args.mode, &clean_args.nframes, &clean_args.nres, &clean_args.edit, &psf.nterm_atoms(), &psf.cterm_atoms(), &psf.cterm_hydrogens(), &(*psf.starting_resn() as i32), &clean_args.catdcd_path, &clean_args.dssp_path, &clean_args.stride_path, &path_prefix);
    }
/*##########################################*/
    
    println!("Writing the results!");

    // depending on mode, writes results to ./results/
    write_results(&clean_args.mode, &clean_args.nframes, &clean_args.nres, &clean_args.dt, &clean_args.edit, &path_prefix);


    let elapsed = start.elapsed();
    println!("Elapsed: {:.6} s", elapsed.as_secs_f64());
}

// Convert edit to bool, mode to lowercase, and unwrap nres and dt
fn clean_args (args: &Args, nres: &u32) -> CleanArgs {
    let mut clean_args = CleanArgs {
        psf_path: args.psf.to_string(),
        dcd_path: args.dcd.to_string(),
        mode: String::from(""),
        nframes: 0,
        nres: 0,
        edit: false,
        dt: 0.0,
        dump: true,
        catdcd_path: String::from(""),
        dssp_path: String::from(""),
        stride_path: String::from(""),
    };

    // Unwrap optional args
    match args.mode.as_deref() {
        Option::Some(x) => {
            clean_args.mode = x.to_lowercase();
            // check to make sure mode is either "dssp" or "stride"
            if clean_args.mode != "dssp" && clean_args.mode != "stride" {
                panic!("Error: mode must be either 'dssp' or 'stride'");
            }
        }
        Option::None    => {clean_args.mode = String::from("dssp");}
    }
    match args.nres {
        Option::Some(x) => {clean_args.nres = x;}    // sets nres to what the user specifies
        Option::None    => {clean_args.nres = *nres;} // defaults nres to # of res in psf file
    }
    match args.edit.as_deref() {
        Option::Some(x) => {clean_args.edit = x.to_lowercase() == "yes" || x.to_lowercase() == "y";}
        Option::None    => {clean_args.edit = true;}
    }
    match args.dt {
        Option::Some(x) => {clean_args.dt = x as f32;}   // sets dt to what the user specifies
        Option::None    => {clean_args.dt = 10.0 as f32;}  // defaults the dt to 10 picoseconds
    }
    match args.dump.as_deref() {
        Option::Some(x) => {clean_args.dump = x.to_lowercase() == "yes" || x.to_lowercase() == "y";}   
        Option::None    => {clean_args.dump = true;}  // defaults rewriting the whole stride or dssp folders 
    }
    match args.catdcd.as_deref() {
        Option::Some(x) => {clean_args.catdcd_path = String::from(x);}   
        Option::None    => {
            if Path::new(&format!("{}", CATDCD_PATH)).exists() {clean_args.catdcd_path = String::from(CATDCD_PATH);}
            else {clean_args.catdcd_path = String::from("catdcd");}
        }   
    }
    match args.dssp.as_deref() {
        Option::Some(x) => {clean_args.dssp_path = String::from(x);}   
        Option::None    => {
            if Path::new(&format!("{}", DSSP_PATH)).exists() {clean_args.dssp_path = String::from(DSSP_PATH);}
            else {clean_args.dssp_path = String::from("dssp");}
        }   
    }
    match args.stride.as_deref() {
        Option::Some(x) => {clean_args.stride_path = String::from(x);}   
        Option::None    => {
            if Path::new(&format!("{}", STRIDE_PATH)).exists() {clean_args.stride_path = String::from(STRIDE_PATH);}
            else {clean_args.stride_path = String::from("stride");}
        }   
    }


    if !Path::new(&format!("{}", clean_args.dcd_path)).exists() {panic!("Your dcd file does not exist. did you remember to get your file path correct?")}
    if !Path::new(&format!("{}", clean_args.psf_path)).exists() {panic!("Your psf file does not exist. did you remember to get your file path correct?")}
    check_path(&clean_args.catdcd_path);
    check_path(if clean_args.mode=="dssp" {&clean_args.dssp_path} else {&clean_args.stride_path});


    match args.nframes {
        Option::Some(x) => {
            let max_frame = get_dcd_frames(&clean_args.catdcd_path, &clean_args.dcd_path);
            if x > max_frame {panic!("You specified nframes equal to {}.\nHowever, according to catdcd, the max frames available in the dcd is {}.\nAccording to the ss_helicity documentation, nframes cannot be greater than the max. I dont make the rules, sorry.", {x}, {max_frame})}
            clean_args.nframes = x;
        }
        Option::None    => {
            clean_args.nframes = get_dcd_frames(&clean_args.catdcd_path, &clean_args.dcd_path);
        }
    }


    // decrease nres by 2 if we are editing. This was in the originial python script
    if !clean_args.edit {
        clean_args.nres -= 2;
    }


    clean_args
}

// panics if the path is both not in $PATH and if it does not exist at its specified location
fn check_path(path: &String){
    if !std::process::Command::new("which")
        .arg(path)
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status()
        .map(|s| s.success())
        .unwrap_or(false)
    {
        if !Path::new(&format!("{}", path)).exists(){
            panic!("'{}' not found in $PATH: ", path);
        }
    }
}

fn get_dcd_frames(catdcd_path: &String, dcd_path: &String) -> u64 {
    let output = Command::new(catdcd_path)
        .arg(dcd_path).output().expect("failed to get frames from dcd with catdcd.");
    let stdout = String::from_utf8_lossy(&output.stdout);
    let lines: Vec<&str> = stdout.lines().collect();
    for line in lines {
        if line.split_whitespace().next().unwrap() == "Total" {
            return line.split_whitespace().nth(2).unwrap().parse::<u64>().unwrap();
        }
    }
    0
}
