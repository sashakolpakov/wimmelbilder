"""List test outcomes from the isolated, pinned PR checkout."""
from pathlib import Path
import sys
import unittest

def main():
    root = Path(sys.argv[1]).resolve()/"local-research"
    sys.path[:0] = [str(root/"src"),str(root/"benchmarks")]
    suite = unittest.defaultTestLoader.discover(str(root/"tests"))
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    return 0 if result.wasSuccessful() else 1

if __name__ == "__main__":
    raise SystemExit(main())
