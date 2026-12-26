# The maximum distance product for a planar set of diameter two

Brian Yu · 26 December 2026 · Proposed draft

`Erdos1045.tex` is the complete typesetting source. It includes the figures as vector paths. The PDF can be read without the source repository. Chapter names and page numbers in the guide are live links. The chapter name in the running header returns to the guide.

The [version 1 release](https://github.com/spiderduckpig/erdos-1045/releases/tag/v1) supplies the mathematical source, numerical verification scripts and certificate files. The instructions below reproduce the typeset manuscript. Instructions for replaying the mathematical checks are on page 3 and in the [proof guide](https://github.com/spiderduckpig/erdos-1045/blob/v1/proof/README.md).

## Build offline

The build uses uv, a locally available managed Python 3.14, Tectonic 0.17.0 with a populated TeX cache, and the locally installed fonts Cambria, Calibri and Consolas. These fonts are embedded in the PDF. The build script uses only the Python standard library.

Run the following command from the directory containing `Erdos1045.tex` and `build.py`.

```powershell
uv run --offline --no-project --managed-python --python 3.14 build.py
```

The script looks for Tectonic at `~/tools/tectonic/tectonic.exe`, then on the executable search path. To choose its location explicitly, append `--tectonic "path/to/tectonic.exe"` to the command.

Tectonic runs in cached-only mode with two reruns for the table of contents and bookmarks. The script sets the build date to 26 December 2026. It checks the TeX log before replacing `Erdos1045.pdf` and prints the file size and SHA-256 digest. Rendering may vary with different font or TeX package versions.
