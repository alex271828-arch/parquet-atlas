import os
if 'SRP_RUN_DIRECTORY' in os.environ:
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
    from input_policy import install
    install()
    sys.path.pop(0)
