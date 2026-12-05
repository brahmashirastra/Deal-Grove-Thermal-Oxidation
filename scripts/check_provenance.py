"""Check every number's provenance chain (rigor layer R1).

Usage: python scripts/check_provenance.py [--strict] [--list] [--json]

--strict exits 1 on any failure; without it the exit code is 0 and the ratchet test (tests/test_provenance.py) decides.
"""
import sys

from oxidation_kinetics.provenance import run

code, text = run(sys.argv[1:])
print(text)
sys.exit(code)
