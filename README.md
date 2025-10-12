# What is this project
This project is my attempt at oxidizing (from the rustacean vernacular) the ss_helicity.py script. The old script was not great at handeling errors, and I wanted to fix that, as well as maybe increase the speed and quality of the code. I have done some benchmarking and it looks like we have the following data:

On a GPU:
|                            | Old Python Script | New Rust Script |
|----------------------------|-------------------|-----------------|
| real time / 100,000 frames | 230m43.377s       | 218m13.268s     |
| user time / 100,000 frames | 92m10.730s        | 85m46.960s      |
|  sys time / 100,000 frames | 52m41.475s        | 41m9.807s       |

Why Rust? Rust is as fast as C++ while also being more ergonomic and enforcing stronger typing and memory saftey.
