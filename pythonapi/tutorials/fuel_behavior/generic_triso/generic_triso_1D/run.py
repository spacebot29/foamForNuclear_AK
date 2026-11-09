import sys
from case import build_case

if __name__ == "__main__":
    endTime = float(sys.argv[1]) if len(sys.argv) > 1 else 5e7
    case, _ = build_case(endTime=endTime)
    case.clean()
    case.run()
