import os
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK, RES = f"{REPO}/work", os.environ.get("RESULTS", f"{REPO}/results")
