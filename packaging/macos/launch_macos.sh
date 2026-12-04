#!/bin/sh
# macOS launcher for the MDATK bundle.
#
# This script sets up the runtime environment (DYLD_LIBRARY_PATH, GTK_DATA_PREFIX)
# and dispatches to the correct PyInstaller entry point based on the launcher name.
#
#   ./mdatk-gui [PROJECT]          GTK 3 interface (windowed, no console)
#   ./mdatk-gui project.mdatk.toml GUI with that project
#   ./rnado-gui [PROJECT]          RNAdo workflow planner (windowed, no console)
#   ./mdatk <command> [args]       command line interface
#
# The launcher scripts (mdatk, mdatk-gui, rnado-gui) are placed in the bundle root
# by the build script and point here via the BUNDLE variable.

HERE="$(cd "$(dirname "$0")" && pwd)"
# The actual PyInstaller bundle is in _internal/
BUNDLE="$HERE/_internal"

# Set DYLD_LIBRARY_PATH for bundled .dylib files (GTK 3, PyGObject, cairo, ...).
# On macOS 10.15+, DYLD_LIBRARY_PATH works for signed and unsigned binaries.
# On macOS 11+, SIP may restrict it for some cases, but our .dylib files are bundled
# next to the binaries so the system loader finds them.
if [ -d "$BUNDLE" ]; then
    export DYLD_LIBRARY_PATH="$BUNDLE${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
fi

# GTK_DATA_PREFIX: tell GTK 3 where the bundle root is (needed for the Cocoa backend to find
# the bundled GTK libraries, icon themes, and GSettings schemas).
export GTK_DATA_PREFIX="$HERE"
export GTK_EXE_PREFIX="$HERE"

# Dispatch based on launcher name
case "$(basename "$0")" in
    mdatk-gui) exec "$BUNDLE/mdatk-gui" gui "$@" ;;
    rnado-gui) exec "$BUNDLE/rnado-gui" "$@" ;;
    mdatk) exec "$BUNDLE/mdatk" "$@" ;;
    *) exec "$BUNDLE/mdatk" "$@" ;;
esac
