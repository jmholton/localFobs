import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))                     # tests/synth.py
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))    # the package, if not installed


def pytest_configure(config):
    config.addinivalue_line('markers', 'network: needs internet (PDB-REDO, monomer library)')
