"""Locations of input data and intermediate results; override with environment variables of the same name."""
import os
PROJ = "/Users/macstudio/Projects"
SPAX_RESULTS = os.environ.get("SPAX_RESULTS", f"{PROJ}/SpaXTalk1106/results")
SPAX_DATA = os.environ.get("SPAX_DATA", f"{PROJ}/SpaXTalk1106/data")
SPAX_DOWNSTREAM = os.environ.get("SPAX_DOWNSTREAM", f"{PROJ}/SpaXTalk1110")
PAPER_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
