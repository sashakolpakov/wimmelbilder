# Replaying the independent near-resonant box count

Use an installed LattE integrale point counter. Set LATTE_COUNT to its absolute path, put its dependency binaries on PATH, and run `python3 -B check.py`. The expected JSON is results.json. The fixed probe was run on macOS using conda-forge's LattE integrale 1.7.6 osx-64 build under Rosetta. Its binary SHA-256 was f652fa3e0dd4949526bb432582058c74c043fe0a9c17317922f950aac2d83779. The two 3-dimensional counts are independent of the counting binary's build.
