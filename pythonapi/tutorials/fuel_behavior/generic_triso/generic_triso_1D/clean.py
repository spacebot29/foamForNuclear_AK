import os
import shutil

if __name__ == "__main__":
    if os.path.isdir("case"):
        shutil.rmtree("case")
    for f in ("results.png",):
        if os.path.isfile(f):
            os.remove(f)
