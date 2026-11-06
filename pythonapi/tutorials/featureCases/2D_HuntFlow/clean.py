# clean.py
import os
import shutil

if __name__ == "__main__":
    # Clean case
    if os.path.isdir("case"):
        shutil.rmtree("case")

    # Clean figures
    if os.path.isdir("figures"):
        shutil.rmtree("figures")
