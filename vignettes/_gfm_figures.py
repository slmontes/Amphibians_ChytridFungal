"""Put back the figures of each vignette's GitHub-flavoured Markdown (gfm) output.

Quarto renders every vignette twice: as self-contained HTML, and as gfm for GitHub, whose
figures live in <name>_files/figure-commonmark/. Embedding the HTML's resources deletes
<name>_files/ after the render, gfm figures included. The figures are kept in the freeze
directory (_freeze/<dir>/<name>/figure-commonmark/), so this post-render step copies them
back next to <name>.md. Standard library only.
"""
import glob
import os
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))

for md in glob.glob(os.path.join(HERE, "*", "*.md")):
    folder, name = os.path.split(os.path.splitext(md)[0])
    src = os.path.join(HERE, "_freeze", os.path.basename(folder), name, "figure-commonmark")
    if not os.path.isdir(src):
        continue
    dst = os.path.join(folder, f"{name}_files", "figure-commonmark")
    shutil.rmtree(dst, ignore_errors=True)
    shutil.copytree(src, dst)
    print(f"gfm figures: {os.path.relpath(dst, HERE)} ({len(os.listdir(dst))} files)")
