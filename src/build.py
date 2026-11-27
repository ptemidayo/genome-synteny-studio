"""Build index.html: inserts engine.js into app_template.html as the Web Worker source.
Usage: python3 src/build.py [output.html]   (default: index.html in the repository root)"""
import os
import sys

d = os.path.dirname(os.path.abspath(__file__))
template = open(os.path.join(d, "app_template.html"), encoding="utf-8").read()
engine = open(os.path.join(d, "engine.js"), encoding="utf-8").read()
assert "</script" not in engine.lower(), "engine.js must not contain a closing script tag"
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(d, "..", "index.html")
with open(out, "w", encoding="utf-8") as f:
    f.write(template.replace("/*__ENGINE__*/", engine))
print("wrote", os.path.abspath(out))
