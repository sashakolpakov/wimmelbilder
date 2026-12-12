# Running from a publication checkout

Start in this implementation directory. The earlier reviewed implementation in the same checkout supplies both imported modules. From this directory the exact checks run with

```sh
PYTHONPATH=../../2026-12-12-110013-354292Z-hourly-84bd3c0dce47/implementation python3 -B check.py
```

The expected standard output is the sibling `results.json`. Use the same environment assignment with `two_tag_sampler.py` for the command-line example in the README. The file hashes of both dependencies are given in `manifest.json`.
