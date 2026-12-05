MDATK @VERSION@ for macOS (beta)
================================

A stand-alone build: no Python, Homebrew or conda environment is needed to run it.

First start: macOS blocks programs downloaded from the internet that are not notarized
("cannot be opened because Apple cannot check it for malicious software"). After unzipping,
clear the download mark of the whole folder once, in Terminal:

  xattr -dr com.apple.quarantine /path/to/@NAME@

Programs (run them in Terminal from this folder, or with their full path):

  ./mdatk-gui [PROJECT]          the analysis window (same as "./mdatk gui [PROJECT]")
  ./rnado-gui [PROJECT]          RNAdo, the workflow planner
  ./mdatk <command> [args]       the command line ("./mdatk --help")

To start them by name from any folder, add this folder to your PATH, e.g. in ~/.zshrc:

  export PATH="/path/to/@NAME@:$PATH"

Keep the folder together: the programs need the _internal folder next to them.

Videos need FFmpeg. If this build has _internal/tools/ffmpeg it is used; otherwise MDATK uses
the ffmpeg on your PATH (e.g. "brew install ffmpeg").

cpptraj (AmberTools) is not included: install AmberTools yourself for trajectory cleaning; MDATK
finds it automatically. The scripts that RNAdo writes are bash scripts written for Linux and
clusters; running them on macOS has not been tested.

Licences: MDATK is free software under the GNU GPL v3 (LICENSE.txt). The third-party software in
this build and its licences are listed in licenses/THIRD_PARTY_NOTICES.txt.

MDATK source and documentation: https://github.com/htchamblee/MDATK
