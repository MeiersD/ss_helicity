# What is this project
The function of this script is to take a .psf topology file and a .dcd trajectory file, and generate files with information about the percent of residues adopting a particular secondary structure at any given time.

## Why make this?
This script already exists in python, but was old and had some issues with error handling and some of the flags did not work.

This project is my attempt at oxidizing (from the rustacean vernacular) the ss_helicity.py script. As a consequence, the script is faster as well. I have done some benchmarking and it looks like we have the following data:

On a GPU:
|                            | Old Python Script | New Rust Script |
|----------------------------|-------------------|-----------------|
| real time / 100,000 frames | 230m43.377s       | 218m13.268s     |
| user time / 100,000 frames | 92m10.730s        | 85m46.960s      |
|  sys time / 100,000 frames | 52m41.475s        | 41m9.807s       |

Why Rust? Rust is as fast as C++ while also being more ergonomic and enforcing stronger typing and memory saftey.
