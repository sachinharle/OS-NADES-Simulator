#!/bin/sh
# Installer of the OS-NADES Simulator for macOS and Linux.
#
#   sh install.sh                 install, or update an earlier installation
#   sh install.sh --uninstall     remove the program; compounds and settings in ~/.osnades stay
#   sh install.sh --help          all options
#
# It creates a private Python environment, installs the package from PyPI, and adds the command `osnades` and an app
# launcher. It needs no administrator rights and changes no shell configuration. ORCA is not included and not
# downloaded: its licence does not allow that. The app's Setup page connects your own copy.

set -eu

NAME="OS-NADES Simulator"
DOCS="https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/INSTALLATION.md"
APP_DIR="${OSNADES_APP_DIR:-$HOME/.local/share/osnades}"
BIN="$HOME/.local/bin/osnades"
MARK="$APP_DIR/.osnades-installer"   # only a folder with this file is ever updated or removed
MAC_APP="$HOME/Applications/$NAME.app"
DESKTOP="${XDG_DATA_HOME:-$HOME/.local/share}/applications/osnades.desktop"
PACKAGE="osnades"
YES=0
LAUNCHER=1

say() { printf '%s\n' "$*"; }
step() { printf '\n==> %s\n' "$*"; }
fail() { printf '\nError: %s\n' "$*" >&2; exit 1; }

usage() {
    cat <<EOF
Installs the $NAME for this user (macOS or Linux).

  sh install.sh [options]

  --uninstall      remove the program; compounds and settings in ~/.osnades stay
  --version X      install this version instead of the newest (for example 0.1.13)
  --from PATH      install from a source folder or a .whl file instead of PyPI
  --no-launcher    only the command, no app icon
  --yes            do not ask questions
  --help           show this text
EOF
}

ask() {  # ask QUESTION: true for yes
    [ "$YES" = 1 ] && return 0
    if ! (: </dev/tty) 2>/dev/null; then   # in a subshell, because a failure here would end some shells
        say "$1 No terminal to ask in: run again with --yes to agree."
        return 1
    fi
    printf '%s [y/N] ' "$1" >/dev/tty
    read -r answer </dev/tty || return 1
    case "$answer" in [yY]*) return 0 ;; *) return 1 ;; esac
}

python_ok() {  # Python 3.11 to 3.13 that can create environments
    "$1" -c 'import sys, venv, ensurepip; sys.exit(not (3, 11) <= sys.version_info[:2] <= (3, 13))' 2>/dev/null
}

find_python() {
    for p in python3.12 python3.13 python3.11 python3; do
        if command -v "$p" >/dev/null 2>&1 && python_ok "$p"; then
            command -v "$p"
            return 0
        fi
    done
    return 1
}

make_environment() {
    if [ -x "$APP_DIR/env/bin/python" ] && python_ok "$APP_DIR/env/bin/python"; then
        say "Updating the installation in $APP_DIR"
        return
    fi
    rm -rf "$APP_DIR/env"   # absent, or its Python was removed or is too old
    if python=$(find_python); then
        say "Python: $python ($("$python" -V 2>&1))"
        "$python" -m venv "$APP_DIR/env"
        return
    fi
    say "No suitable Python (3.11 to 3.13, with venv) was found."
    if command -v uv >/dev/null 2>&1; then
        uv=$(command -v uv)
    else
        ask "Download Python 3.12 for this program only, with the tool uv from https://astral.sh?" ||
            fail "Python is needed. Install Python 3.12 (Debian and Ubuntu also need the package python3-venv), then run
this installer again. See $DOCS"
        curl -LsSf https://astral.sh/uv/install.sh -o "$APP_DIR/uv-install.sh" || fail "could not download uv."
        UV_INSTALL_DIR="$APP_DIR/uv" UV_NO_MODIFY_PATH=1 sh "$APP_DIR/uv-install.sh" >/dev/null 2>&1 ||
            fail "could not install uv."
        rm -f "$APP_DIR/uv-install.sh"
        uv="$APP_DIR/uv/uv"
    fi
    UV_PYTHON_INSTALL_DIR="$APP_DIR/python" "$uv" venv --quiet --seed --managed-python --python 3.12 "$APP_DIR/env" ||
        fail "could not set up Python 3.12."
}

# Started by the icon, in a terminal window: it shows messages, and closing it stops the app.
write_start_script() {
    cat >"$APP_DIR/start.command" <<EOF
#!/bin/sh
# Written by install.sh
printf '%s\n\n' "$NAME is starting; it opens in your browser." "Keep this window open. To stop the app, close it or press Ctrl+C."
export STREAMLIT_SERVER_ADDRESS=localhost STREAMLIT_SERVER_SHOW_EMAIL_PROMPT=false
export STREAMLIT_BROWSER_GATHER_USAGE_STATS=false
"$APP_DIR/env/bin/osnades" app || { printf '\n%s ' "The app stopped with an error (see above). Press Enter to close."; read -r _; }
EOF
    chmod +x "$APP_DIR/start.command"
}

mac_launcher() {
    if [ -e "$MAC_APP" ] && ! grep -qs "Written by install.sh" "$MAC_APP/Contents/MacOS/start"; then
        say "Not replaced, because another program made it: $MAC_APP"
        return
    fi
    mkdir -p "$MAC_APP/Contents/MacOS" "$MAC_APP/Contents/Resources"
    cat >"$MAC_APP/Contents/Info.plist" <<EOF
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
<key>CFBundleName</key><string>$NAME</string>
<key>CFBundleIdentifier</key><string>io.github.sachinharle.osnades</string>
<key>CFBundleExecutable</key><string>start</string>
<key>CFBundleIconFile</key><string>icon</string>
<key>CFBundlePackageType</key><string>APPL</string>
<key>CFBundleShortVersionString</key><string>$1</string>
<key>LSUIElement</key><true/>
</dict></plist>
EOF
    cat >"$MAC_APP/Contents/MacOS/start" <<EOF
#!/bin/sh
# Written by install.sh
exec open -a Terminal "$APP_DIR/start.command"
EOF
    chmod +x "$MAC_APP/Contents/MacOS/start"
    if [ -n "$2" ]; then
        sips -s format icns "$2" --out "$MAC_APP/Contents/Resources/icon.icns" >/dev/null 2>&1 || true
    fi
    touch "$MAC_APP"
    say "App: $MAC_APP (also in Spotlight)"
}

linux_launcher() {
    if [ -e "$DESKTOP" ] && ! grep -qs "Written by install.sh" "$DESKTOP"; then
        say "Not replaced, because another program made it: $DESKTOP"
        return
    fi
    mkdir -p "$(dirname "$DESKTOP")"
    # an interactive shell reads ~/.bashrc, where OPI_MPI and XTBEXE are usually set
    cat >"$DESKTOP" <<EOF
[Desktop Entry]
# Written by install.sh
Type=Application
Name=$NAME
Comment=Solubility and deep eutectic solvents with ORCA and openCOSMO-RS
Exec="${SHELL:-/bin/sh}" -ic "exec '$APP_DIR/start.command'"
Icon=${2:-applications-science}
Terminal=true
Categories=Science;Chemistry;Education;
EOF
    say "App: $NAME, in the applications menu"
}

install() {
    step "Installing the $NAME"
    if [ -d "$APP_DIR" ] && [ ! -e "$MARK" ] && [ -n "$(ls -A "$APP_DIR")" ]; then
        fail "$APP_DIR exists and was not made by this installer. Move it away, or choose another folder:
OSNADES_APP_DIR=/another/folder sh install.sh"
    fi
    mkdir -p "$APP_DIR"
    : >"$MARK"
    make_environment

    step "Downloading and installing the packages (a few minutes the first time, with no messages)"
    py="$APP_DIR/env/bin/python"   # with -I, so that files in the current folder are not mistaken for modules
    "$py" -I -m pip install --quiet --disable-pip-version-check --upgrade "$PACKAGE" ||
        fail "the packages could not be installed (see above). Check the internet connection and run this again."
    # these are the parts that need compiled libraries
    "$py" -I -c 'import opencosmorspy, opi, rdkit.Chem, streamlit' || fail "the installation is incomplete (see above)."
    version=$("$py" -I -c 'import osnades; print(osnades.__version__)')

    step "Adding the command and the app"
    mkdir -p "$(dirname "$BIN")"
    if [ -e "$BIN" ] || [ -L "$BIN" ]; then
        [ "$(readlink "$BIN" 2>/dev/null)" = "$APP_DIR/env/bin/osnades" ] || other=1
    fi
    if [ "${other:-0}" = 1 ]; then
        say "Not replaced, because another program made it: $BIN"
        BIN="$APP_DIR/env/bin/osnades"
    else
        ln -sf "$APP_DIR/env/bin/osnades" "$BIN"
    fi
    say "Command: $BIN"
    if [ "$LAUNCHER" = 1 ]; then
        write_start_script
        icon=$("$py" -I -c 'import osnades, pathlib; p = pathlib.Path(osnades.__file__).with_name("data") / "icon.png"; print(p if p.is_file() else "")')
        if [ "$(uname)" = Darwin ]; then mac_launcher "$version" "$icon"; else linux_launcher "$version" "$icon"; fi
    fi

    step "Done: version $version"
    found=$(command -v osnades 2>/dev/null || true)
    if [ "$LAUNCHER" = 1 ]; then
        say "Open \"$NAME\" from your apps, or run: $BIN app"
    else
        say "Start it with: $BIN app"
    fi
    if [ -n "$found" ] && [ "$found" != "$BIN" ]; then
        say "Note: the short command 'osnades' starts another copy, $found."
    elif [ -z "$found" ]; then
        say "To use the short command 'osnades', add ~/.local/bin to your PATH."
    fi
    say "The Setup page then connects your own copy of ORCA, which is free for academic and private non-commercial use."
    say "ORCA is not part of this program. To remove the program: sh install.sh --uninstall"
}

uninstall() {
    [ -e "$MARK" ] || fail "no installation made by this installer in $APP_DIR."
    say "This removes the program in $APP_DIR, its command and its app icon."
    say "Your compounds and settings in ~/.osnades stay."
    ask "Remove it?" || fail "nothing was removed."
    [ "$(readlink "$BIN" 2>/dev/null)" = "$APP_DIR/env/bin/osnades" ] && rm -f "$BIN"
    if grep -qs "Written by install.sh" "$MAC_APP/Contents/MacOS/start"; then rm -rf "$MAC_APP"; fi
    if grep -qs "Written by install.sh" "$DESKTOP"; then rm -f "$DESKTOP"; fi
    # only what the installer made, so that a file someone put there survives
    rm -rf "$APP_DIR/env" "$APP_DIR/uv" "$APP_DIR/python"
    rm -f "$APP_DIR/start.command" "$APP_DIR/uv-install.sh" "$MARK"
    rmdir "$APP_DIR" 2>/dev/null || say "Kept, because it holds other files: $APP_DIR"
    say "Removed."
}

main() {  # everything is a function, so a download that broke off runs nothing
    action=install
    while [ $# -gt 0 ]; do
        case "$1" in
            --uninstall) action=uninstall ;;
            --version) [ $# -gt 1 ] || fail "--version needs a number."; PACKAGE="osnades==$2"; shift ;;
            --from) [ $# -gt 1 ] || fail "--from needs a path."; [ -e "$2" ] || fail "$2 does not exist."; PACKAGE="$2"; shift ;;
            --no-launcher) LAUNCHER=0 ;;
            --yes) YES=1 ;;
            --help | -h) usage; exit 0 ;;
            *) usage; fail "unknown option $1" ;;
        esac
        shift
    done
    case "$(uname)" in Darwin | Linux) ;; *) fail "only macOS and Linux are supported (Windows: see $DOCS)." ;; esac
    [ "$(id -u)" != 0 ] || [ "${OSNADES_ALLOW_ROOT:-0}" = 1 ] || fail "run this as a normal user, without sudo."
    case "$APP_DIR" in /*) ;; *) fail "OSNADES_APP_DIR must be a full path." ;; esac
    $action
}

main "$@"
