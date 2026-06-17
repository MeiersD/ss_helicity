/*
 * This file is where all of the functions related to the parsing of the dssp/stride outputs
 * occurs. Because these two programs have very different styles of outputs, different methods of
 * parsing must be used. I tried to refactor two seperate scripts into one larger script 
 * (get_ss_number) and two smaller ones, (get_ss_number_dssp and get_ss_number_stride), but it
 * still looks pretty messy.
 *
 * If you have any questions about how how exactly the data is being generated from each SS
 * identification output, it will be here. The output for each of these programs is a tuple, 
 * which is a data structure which can hold several other datastructures of mismatched types. The
 * tuple has two elements, a Vector of unsigned 64bit ints, and an option of a hashmap with usigned
 * 32bit int keys and signed 32bit int values. Hope that makes sense. Options are tought to
 * understand if you are new to Rust, but basically they are a saftey net, and is very useful here,
 * as there are some lines (like the dssp and stride headers) which have no SS information and we
 * can return None instead of a hashmap
 *
 * The key feature here is that regardless of whether the script is being used in stride or dssp
 * mode, we still return the same tuple, which is nicer for reading the code in write_results.rs
 *
 */


pub(crate) mod write_helpers {
    use crate::pdb_edit_helpers::oxidized_consts;
    use std::collections::HashMap;
    use std::fs;
    use std::fs::File;
    use std::io::{BufReader, BufRead};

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

    pub(crate) fn remove_ss_data(is_dssp: &bool, path_prefix: &String) {
        let mode = if *is_dssp {"dssp"} else {"stride"};
        let path_to_remove = &format!("{}{}", path_prefix, mode);
        // This performs the equivalent of 'rm -r'
        fs::remove_dir_all(path_to_remove).expect(&format!("I had trouble removing the secondary structure data files in your {} folder", path_to_remove));
        fs::remove_dir_all(path_prefix).expect(&format!("I had trouble removing the {} directory", path_prefix));
    }

    
}
