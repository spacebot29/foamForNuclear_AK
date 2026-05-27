import os
import shutil

CASE_FOLDER = "compactTRISO"

if __name__ == "__main__":
    if os.path.isdir(CASE_FOLDER):
        shutil.rmtree(CASE_FOLDER)
    if os.path.isdir("figures"):
        shutil.rmtree("figures")
