from produce import HERE, execute
import json

if __name__ == "__main__":
    rows=execute("precision.gp","comparedepth(5,100000);")
    print(*rows,sep="\n")
    (HERE/"precision.txt").write_text("\n".join(rows)+"\n")
