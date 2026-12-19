import os
import re

R_FILE = os.environ.get(
    "R_MODEL_FILE",
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "main_figure_merged.R"),
)

def _strip_comments(text):
    return "\n".join(line.split("#", 1)[0] for line in text.splitlines())

def read_r_params(name, path=R_FILE):
    with open(path) as f:
        src = f.read()

    m = re.search(rf"^{re.escape(name)}\s*<-\s*list\(", src, re.MULTILINE)
    if m is None:
        raise ValueError(f"{name} not found in {path}")

    i = m.end()
    depth = 1
    while depth:
        if src[i] == "(":
            depth += 1
        elif src[i] == ")":
            depth -= 1
        i += 1
    body = _strip_comments(src[m.end():i - 1])

    params = {}
    for key, val in re.findall(r"(\w+)\s*=\s*(-?[\d.eE+-]+)", body):
        params[key] = float(val)
    if not params:
        raise ValueError(f"no parameters parsed from {name}")
    return params

if __name__ == "__main__":
    for nm in ("default_params_row1", "default_params_new"):
        print(f"\n{nm}:")
        for k, v in read_r_params(nm).items():
            print(f"  {k:10s} {v!r}")
