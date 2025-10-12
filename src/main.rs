
use std::time::Instant;
use clap::Parser;
use ss_helicity::oxidized::dump_frames;
use ss_helicity::protein::Protein;
use ss_helicity::controller::write_results;

#[derive(Parser, Debug, Clone)]
#[command(version, about, long_about = None)]
struct Args {
    /// Path of the psf file
    #[arg(long, help = "Topology file in XPLOR format (.psf)")]
    psf: String,

    /// Path of the dcd file
    #[arg(long, help = "Trajectory file (.dcd)")]
    dcd: String,

    /// mode
    #[arg(long, help = "The mode to run this script in, either Stride or DSSP. Case does not matter")]
    mode: String,

    /// Number of frames in the dcd
    #[arg(long, help = "The number of frames which the script will analyze")]
    nframes: u64,

    /// boolean for editing the caps
    #[arg(long, help = "Pass y(es) to edit the capping residues, n(o) to keep pdbs exactly the same")]
    edit: String,


    /// number of residues in the peptide
    #[arg(long, help = "Optional agument specifying the residue count. Defaults to the nres in the psf")]
    nres: Option<u32>,

    /// Optional dt
    #[arg(long, help = "Optional argument specifying the timestep in picoseconds. Defaults to 10 ps")]
    dt: Option<f32>,

    /// Optional dump
    #[arg(short, long, help = "Optional argument specifying whether to run dump_frames. Defaults to yes (yes will take much longer)")]
    dump: Option<bool>,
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
}

fn main() {
    // Start timer
    let start = Instant::now();

    // This function sets up args as a struct with properties equal to the flags. 
    // (e.g. if --psf "my/psf/path.psf" then ars.psf = "my/psf/path.psf")
    let args = Args::parse();

    // This creates a Protein object. The Protein object has useful methods for
    // extracting the atom names for the capping residues, among other things. Useful stuff like
    // a vector of atom names 
    let mut protein = Protein::new(&args.psf);
    
    // calculates nres based on the number of residues in the psf file
    protein.set_nres();

    // reads the psf file to find the names of the capping atoms
    protein.set_term_atoms(); 

    // clean the arguments, and store them in a new data structure
    let clean_args : CleanArgs = clean_args(&args, protein.nres()); 

/*##########################################*/
//# Dump frames (uncomment this if you want. I would reccommend just using the --dump flag, though)
    if clean_args.dump {
        dump_frames(&clean_args.psf_path, &clean_args.dcd_path, &clean_args.mode, &clean_args.nframes, &clean_args.nres, &clean_args.edit, &protein.nterm_atoms(), &protein.cterm_atoms(), &protein.cterm_hydrogens(), &(*protein.starting_resn() as i32));
    }
/*##########################################*/
    
    // depending on mode, writes results to ./results/
    write_results(&clean_args.mode, &clean_args.nframes, &clean_args.nres, &clean_args.dt);

    let elapsed = start.elapsed();
    println!("Elapsed: {:.6} s", elapsed.as_secs_f64());
}

// Convert edit to bool, mode to lowercase, and unwrap nres and dt
fn clean_args (args: &Args, nres: &u32) -> CleanArgs {
    let mut clean_args = CleanArgs {
        psf_path: args.psf.to_string(),
        dcd_path: args.dcd.to_string(),
        mode: args.mode.to_lowercase(),
        nframes: args.nframes,
        nres: 0,
        edit: false,
        dt: 0.0,
        dump: true,
    };

    // Unwrap nres
    match args.nres {
        Option::Some(x) => {clean_args.nres = x;}    // sets nres to what the user specifies
        Option::None    => {clean_args.nres = *nres;} // defaults nres to # of res in psf file
    }
    match args.dt {
        Option::Some(x) => {clean_args.dt = x as f32;}   // sets dt to what the user specifies
        Option::None    => {clean_args.dt = 10.0 as f32;}  // defaults the dt to 10 picoseconds
    }
    match args.dump {
        Option::Some(x) => {clean_args.dump = x;}   // sets dt to what the user specifies
        Option::None    => {clean_args.dump = true;}  // defaults the dt to 10 picoseconds
    }

    // Convert edit to bool
    clean_args.edit = args.edit.to_lowercase() == "yes" || args.edit.to_lowercase() == "y";

    // decrease nres by 2 if we are editing
    if !clean_args.edit {
        clean_args.nres -= 2;
    }

    // check to make sure mode is either "dssp" or "stride"
    if clean_args.mode != "dssp" && clean_args.mode != "stride" {
        panic!("Error: mode must be either 'dssp' or 'stride'");
    }

    clean_args
}


