#!/usr/bin/env bash
set -euo pipefail

APP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CHECK_CONFIG=0
REQUESTED_START_PORT=""
if [[ "${1:-}" == "--check-config" ]]; then
  CHECK_CONFIG=1
elif [[ -n "${1:-}" ]]; then
  REQUESTED_START_PORT="$1"
fi
# Only SSH tunnels and other processes on the server itself may reach Shiny.
HOST="127.0.0.1"
# The app can run on any development/login node. Use the node that actually
# launched this process in the printed SSH command; sites with an SSH alias or
# gateway can override it explicitly with CSL_WEB_SSH_HOST.
NODE_HOST="$(hostname -s 2>/dev/null || hostname 2>/dev/null || true)"
if [[ -z "$NODE_HOST" ]]; then
  NODE_HOST="$(hostname 2>/dev/null || true)"
fi
if [[ -z "$NODE_HOST" ]]; then
  printf '\033[31mCould not determine the current server hostname. CodeSpringApp was not started.\033[0m\n'
  exit 1
fi
SSH_HOST="${CSL_WEB_SSH_HOST:-$NODE_HOST}"

USER_NAME="$(id -un 2>/dev/null || true)"
if [[ -z "$USER_NAME" ]]; then
  printf '\033[31mCould not determine the effective Unix user. CodeSpringApp was not started.\033[0m\n'
  exit 1
fi

USER_HOME=""
if command -v getent >/dev/null 2>&1; then
  USER_HOME="$(getent passwd "$USER_NAME" 2>/dev/null | awk -F: 'NR == 1 { print $6 }')" || USER_HOME=""
elif command -v dscl >/dev/null 2>&1; then
  USER_HOME="$(dscl . -read "/Users/$USER_NAME" NFSHomeDirectory 2>/dev/null | awk 'NR == 1 { print $2 }')" || USER_HOME=""
fi
if [[ -z "$USER_HOME" && -n "$(command -v Rscript 2>/dev/null || true)" ]]; then
  USER_HOME="$(Rscript -e 'user <- commandArgs(TRUE)[1]; home <- path.expand(paste0("~", user)); if (!identical(home, paste0("~", user))) cat(home)' "$USER_NAME" 2>/dev/null)" || USER_HOME=""
fi
if [[ -z "$USER_HOME" || ! -d "$USER_HOME" ]]; then
  printf '\033[31mCould not determine a valid home directory for Unix user %s. CodeSpringApp was not started.\033[0m\n' "$USER_NAME"
  exit 1
fi
USER_HOME="$(cd "$USER_HOME" && pwd -P)"

# Give every Unix account its own predictable port block by default.  This
# avoids two people who start the launcher at the same time racing for 8601.
# A numeric argument still explicitly selects a different starting port.
USER_ID="$(id -u 2>/dev/null || true)"
if [[ -n "$REQUESTED_START_PORT" ]]; then
  START_PORT="$REQUESTED_START_PORT"
elif [[ "$USER_ID" =~ ^[0-9]+$ ]]; then
  START_PORT="$((20000 + (USER_ID % 20000)))"
else
  START_PORT=8601
fi
if [[ ! "$START_PORT" =~ ^[0-9]+$ ]] || (( START_PORT < 1024 || START_PORT > 65435 )); then
  printf '\033[31mStarting port must be a number from 1024 to 65435.\033[0m\n'
  exit 1
fi
MAX_PORT="${CSL_WEB_MAX_PORT:-$((START_PORT + 99))}"
if [[ ! "$MAX_PORT" =~ ^[0-9]+$ ]] || (( MAX_PORT < START_PORT || MAX_PORT > 65535 )); then
  printf '\033[31mCSL_WEB_MAX_PORT must be a number from %s to 65535.\033[0m\n' "$START_PORT"
  exit 1
fi

path_within_user_home() {
  local path="$1"
  local parent
  local resolved
  if [[ -e "$path" ]]; then
    if [[ -d "$path" ]]; then
      resolved="$(cd "$path" && pwd -P)"
    else
      parent="$(cd "$(dirname "$path")" && pwd -P)"
      resolved="$parent/$(basename "$path")"
    fi
  else
    parent="$(dirname "$path")"
    [[ -d "$parent" ]] || return 1
    parent="$(cd "$parent" && pwd -P)"
    resolved="$parent/$(basename "$path")"
  fi
  [[ "$resolved" == "$USER_HOME" || "$resolved" == "$USER_HOME/"* ]]
}

# A BSR-managed shared install (one pinned copy of CodeSpringApp + CodeSpringLab for everyone) is
# marked by a CODESPRING_MANAGED_INSTALL file in the folder that holds both checkouts.
managed_install() {
  local parent
  parent="$(cd "$(dirname "$1")" 2>/dev/null && pwd -P)" || return 1
  [[ -f "$parent/CODESPRING_MANAGED_INSTALL" ]]
}

if ! path_within_user_home "$APP_DIR" && ! managed_install "$APP_DIR"; then
  printf '\033[31mRefusing to start a CodeSpringApp checkout outside %s\033[0m\n' "$USER_HOME"
  printf 'Log in as %s and clone or pull CodeSpringApp inside that user home.\n' "$USER_NAME"
  exit 1
fi

export HOME="$USER_HOME"
export USER="$USER_NAME"
export LOGNAME="$USER_NAME"

if [[ -n "${CSL_CODESPRINGLAB_ROOT:-}" ]]; then
  CSL_ROOT="$CSL_CODESPRINGLAB_ROOT"
elif managed_install "$APP_DIR" && [[ -d "$(dirname "$APP_DIR")/CodeSpringLab/scripts_DoNotTouch" ]]; then
  CSL_ROOT="$(dirname "$APP_DIR")/CodeSpringLab"
elif [[ -d "$USER_HOME/CodeSpringLab/scripts_DoNotTouch" ]]; then
  CSL_ROOT="$USER_HOME/CodeSpringLab"
else
  CSL_ROOT="$USER_HOME/CSH/CodeSpringLab"
fi
LOG_DIR="${CSL_WEB_LOG_DIR:-$USER_HOME/.codespringweb}"
FETCHNGS_RESULTS_ROOT="${CSL_FETCHNGS_RESULTS_ROOT:-$USER_HOME/csl_results/fetchngs}"
FETCHNGS_RUNTIME_ROOT="${CSL_FETCHNGS_RUNTIME_ROOT:-$USER_HOME/.codespringflow}"
if ! path_within_user_home "$CSL_ROOT" && ! managed_install "$CSL_ROOT"; then
  printf '\033[31mRefusing CodeSpringLab root outside %s:\033[0m %s\n' "$USER_HOME" "$CSL_ROOT"
  exit 1
fi
if ! path_within_user_home "$LOG_DIR"; then
  printf '\033[31mRefusing CodeSpringApp config/log directory outside %s:\033[0m %s\n' "$USER_HOME" "$LOG_DIR"
  exit 1
fi
if [[ ! -d "$CSL_ROOT/scripts_DoNotTouch" ]]; then
  printf '\033[31mCodeSpringLab root not found:\033[0m %s\n' "$CSL_ROOT"
  printf 'Run again with: \033[1mCSL_CODESPRINGLAB_ROOT=/path/to/CodeSpringLab %s\033[0m\n' "$0"
  exit 1
fi

if [[ "$CHECK_CONFIG" == "1" ]]; then
  printf '\033[32mCodeSpringApp configuration is isolated correctly.\033[0m\n'
  printf 'Unix user: %s\n' "$USER_NAME"
  printf 'Default private port block: %s-%s\n' "$START_PORT" "$MAX_PORT"
  printf 'User home: %s\n' "$USER_HOME"
  printf 'CodeSpringApp: %s\n' "$APP_DIR"
  printf 'CodeSpringLab: %s\n' "$CSL_ROOT"
  printf 'Private app state: %s\n' "$LOG_DIR"
  printf 'FetchNGS results root: %s\n' "$FETCHNGS_RESULTS_ROOT"
  printf 'FetchNGS runtime root: %s\n' "$FETCHNGS_RUNTIME_ROOT"
  exit 0
fi

mkdir -p "$LOG_DIR"
R_MAKEVARS_FILE="$LOG_DIR/Makevars.codespringweb"

write_codespring_r_makevars() {
  if [[ ! -f "$R_MAKEVARS_FILE" ]]; then
    {
      printf 'CFLAGS=-O2 -pipe -fPIC\n'
      printf 'CXXFLAGS=-O2 -pipe -fPIC\n'
      printf 'CXX11FLAGS=-O2 -pipe -fPIC\n'
      printf 'CXX14FLAGS=-O2 -pipe -fPIC\n'
      printf 'CXX17FLAGS=-O2 -pipe -fPIC\n'
      printf 'CXX20FLAGS=-O2 -pipe -fPIC\n'
    } > "$R_MAKEVARS_FILE"
  fi
}

write_codespring_r_makevars

generate_access_token() {
  if command -v openssl >/dev/null 2>&1; then
    openssl rand -hex 32
  else
    Rscript -e 'set.seed(NULL); cat(paste(sample(c(0:9, letters[1:6]), 64, replace = TRUE), collapse = ""))'
  fi
}

ACCESS_TOKEN="$(generate_access_token)"
if [[ ! "$ACCESS_TOKEN" =~ ^[0-9a-f]{64}$ ]]; then
  printf '\033[31mCould not generate a secure CodeSpringApp access token.\033[0m\n'
  exit 1
fi

IDLE_SHUTDOWN_SECONDS="${CSL_WEB_IDLE_SHUTDOWN_SECONDS:-300}"
if [[ ! "$IDLE_SHUTDOWN_SECONDS" =~ ^[0-9]+$ ]]; then
  printf '\033[31mCSL_WEB_IDLE_SHUTDOWN_SECONDS must be a non-negative whole number.\033[0m\n'
  exit 1
fi

printf 'Checking server R packages...\n' >&2
R_MAKEVARS_USER="$R_MAKEVARS_FILE" Rscript - <<'RS'
packages <- c("DT", "base64enc", "ggplot2", "pheatmap", "plotly")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
install_missing <- function(pkg) {
  lib <- Sys.getenv("R_LIBS_USER")
  if (!nzchar(lib)) {
    version <- paste(R.version$major, strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1], sep = ".")
    lib <- file.path(path.expand("~"), "R", paste0(R.version$platform, "-library"), version)
  }
  lib <- path.expand(strsplit(lib, .Platform$path.sep, fixed = TRUE)[[1]][1])
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(lib, .libPaths()))
  message("Installing ", pkg, " into your R user library...")
  install.packages(pkg, lib = lib, repos = "https://cloud.r-project.org")
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Could not load ", pkg, " after installation.")
}
for (pkg in missing) {
  if (pkg == "plotly") {
    tryCatch(install_missing(pkg), error = function(e)
      message(conditionMessage(e), " Continuing with the static scRNA UMAP view."))
  } else {
    install_missing(pkg)
  }
}
RS

current_user() {
  id -un 2>/dev/null || true
}

pid_user() {
  ps -o user= -p "$1" 2>/dev/null | awk '{print $1}' || true
}

pid_command() {
  ps -o command= -p "$1" 2>/dev/null || true
}

looks_like_codespring_app() {
  local cmd="$1"
  [[ "$cmd" =~ (CodeSpringApp|CodeSpringWeb|codespringweb_[0-9]+\.log) ]]
}

stop_pid_if_ours() {
  local pid="$1"
  local reason="$2"
  local owner
  local me
  local cmd
  pid="${pid//[!0-9]/}"
  [[ -n "$pid" ]] || return 1
  kill -0 "$pid" 2>/dev/null || return 1
  me="$(current_user)"
  owner="$(pid_user "$pid")"
  cmd="$(pid_command "$pid")"
  if [[ -z "$owner" || -z "$me" || "$owner" != "$me" ]]; then
    return 1
  fi
  if ! looks_like_codespring_app "$cmd"; then
    return 1
  fi
  kill "$pid" 2>/dev/null || true
  sleep 0.4
  if kill -0 "$pid" 2>/dev/null; then
    kill -9 "$pid" 2>/dev/null || true
  fi
  printf '\033[33mStopped previous CodeSpringApp process %s (%s).\033[0m\n' "$pid" "$reason"
  return 0
}

cleanup_previous_codespring_app_ports() {
  local pid
  local pf

  shopt -s nullglob
  for pf in "$LOG_DIR"/codespringweb_*.pid "$LOG_DIR"/codespringapp_*.pid; do
    pid="$(head -n 1 "$pf" 2>/dev/null || true)"
    stop_pid_if_ours "$pid" "pidfile $(basename "$pf")" || true
    rm -f "$pf" "${pf%.pid}.url"
  done
  shopt -u nullglob

  # On Linux, a kernel socket snapshot avoids an lsof process scan when
  # nothing in this user's port block needs cleaning up.
  local listeners
  if command -v ss >/dev/null 2>&1 && listeners=$(ss -H -ltn 2>/dev/null); then
    if ! awk -v low="$START_PORT" -v high="$MAX_PORT" '
      { port = $4; sub(/^.*:/, "", port); if (port + 0 >= low && port + 0 <= high) busy = 1 }
      END { exit !busy }' <<< "$listeners"; then
      return 0
    fi
  fi

  if command -v lsof >/dev/null 2>&1; then
    while IFS= read -r pid; do
      stop_pid_if_ours "$pid" "port range $START_PORT-$MAX_PORT" || true
    done < <(lsof -nP -a -u "$(id -u)" -iTCP:"$START_PORT-$MAX_PORT" -sTCP:LISTEN -t 2>/dev/null || true)
  fi
}

printf 'Checking for a previous CodeSpring session...\n' >&2
cleanup_previous_codespring_app_ports

port_is_busy() {
  local port="$1"

  local listeners
  if command -v ss >/dev/null 2>&1 && listeners=$(ss -H -ltn 2>/dev/null); then
    awk -v port="$port" '$4 ~ (":" port "$") { busy = 1 } END { exit !busy }' <<< "$listeners"
    return $?
  fi

  if command -v lsof >/dev/null 2>&1 && lsof -nP -iTCP:"$port" -sTCP:LISTEN -t >/dev/null 2>&1; then
    return 0
  fi

  if command -v netstat >/dev/null 2>&1 && netstat -ltn 2>/dev/null | awk '{print $4}' | grep -Eq "(^|:)$port$"; then
    return 0
  fi

  return 1
}

PORT=""
for candidate in $(seq "$START_PORT" "$MAX_PORT"); do
  if ! port_is_busy "$candidate"; then
    PORT="$candidate"
    break
  fi
done

if [[ -z "$PORT" ]]; then
  printf '\033[31mNo open CodeSpringApp port found from %s to %s.\033[0m\n' "$START_PORT" "$MAX_PORT"
  printf 'Try a different starting port, for example: \033[1m%s 8700\033[0m\n' "$0"
  exit 1
fi

if [[ "$PORT" != "$START_PORT" ]]; then
  printf '\033[33mPort %s was busy, so CodeSpringApp will use port %s instead.\033[0m\n' "$START_PORT" "$PORT"
fi

APP_PID=""
LOG_FILE=""

for candidate in $(seq "$PORT" "$MAX_PORT"); do
  PORT="$candidate"
  LOG_FILE="$LOG_DIR/codespringweb_${PORT}.log"

  # Keep R's temp folder out of /tmp: login nodes purge old /tmp files, and a
  # long-running app then loses its tempdir (DataTables "Ajax error", failed
  # downloads). One folder per node+port; this port is free on this node, so
  # anything left there is from a dead run and safe to clear.
  APP_TMPDIR="$LOG_DIR/tmp/${NODE_HOST}_${PORT}"
  rm -rf "$APP_TMPDIR"
  mkdir -p "$APP_TMPDIR"
  chmod 700 "$APP_TMPDIR"

  printf 'Starting Shiny on %s port %s...\n' "$NODE_HOST" "$PORT" >&2
  nohup env HOME="$USER_HOME" USER="$USER_NAME" LOGNAME="$USER_NAME" \
    TMPDIR="$APP_TMPDIR" \
    CSL_CODESPRINGLAB_ROOT="$CSL_ROOT" CSL_WEB_HOME="$LOG_DIR" CSL_WEB_APP_ROOT="$APP_DIR" \
    CSL_FETCHNGS_RESULTS_ROOT="$FETCHNGS_RESULTS_ROOT" \
    CSL_FETCHNGS_RUNTIME_ROOT="$FETCHNGS_RUNTIME_ROOT" \
    CSL_SCANPY_SIF="${CSL_SCANPY_SIF:-}" \
    CSL_WEB_ACCESS_TOKEN="$ACCESS_TOKEN" CSL_WEB_IDLE_SHUTDOWN_SECONDS="$IDLE_SHUTDOWN_SECONDS" \
    Rscript -e 'args <- commandArgs(TRUE); shiny::runApp(args[1], host = args[2], port = as.integer(args[3]),
      launch.browser = function(url) file.create(file.path(Sys.getenv("TMPDIR"), "shiny-ready")))' "$APP_DIR" "$HOST" "$PORT" > "$LOG_FILE" 2>&1 &
  APP_PID="$!"
  echo "$APP_PID" > "$LOG_DIR/codespringweb_${PORT}.pid"

  # Shiny invokes its browser callback after successfully binding the port.
  # Each attempt starts with a fresh private temp directory.
  while [[ ! -f "$APP_TMPDIR/shiny-ready" ]] && kill -0 "$APP_PID" 2>/dev/null; do
    sleep 0.2
  done
  if kill -0 "$APP_PID" 2>/dev/null; then
    break
  fi

  if grep -Eqi "address already in use|Failed to create server|port.*busy|cannot open.*port" "$LOG_FILE" 2>/dev/null; then
    rm -f "$LOG_DIR/codespringweb_${PORT}.pid"
    printf '\033[33mPort %s became busy while starting, trying %s instead.\033[0m\n' "$PORT" "$((PORT + 1))"
    APP_PID=""
    continue
  fi

  printf '\033[31mCodeSpringApp did not start. Last log lines:\033[0m\n'
  tail -40 "$LOG_FILE" || true
  exit 1
done

if [[ -z "$APP_PID" ]] || ! kill -0 "$APP_PID" 2>/dev/null; then
  printf '\033[31mNo open CodeSpringApp port found from %s to %s.\033[0m\n' "$START_PORT" "$MAX_PORT"
  exit 1
fi

APP_URL="http://localhost:${PORT}/?token=${ACCESS_TOKEN}"
URL_FILE="$LOG_DIR/codespringweb_${PORT}.url"
printf '%s\n' "$APP_URL" > "$URL_FILE"
chmod 600 "$URL_FILE"

printf '\n\033[32mCodeSpringApp is running on %s port %s.\033[0m\n' "$NODE_HOST" "$PORT"
printf '\033[1;36mCopy/paste this command into your laptop terminal:\033[0m\n'
printf '\033[1mssh -N -L %s:localhost:%s %s@%s\033[0m\n' "$PORT" "$PORT" "$USER_NAME" "$SSH_HOST"
printf '\033[1;36mThen open this private URL:\033[0m \033[1m%s\033[0m\n' "$APP_URL"
if [[ "$IDLE_SHUTDOWN_SECONDS" == "0" ]]; then
  printf '\033[90mAutomatic idle shutdown: disabled\033[0m\n'
else
  printf '\033[90mAutomatic idle shutdown: %s seconds after the last browser session closes\033[0m\n' "$IDLE_SHUTDOWN_SECONDS"
fi
printf '\033[90mServer log: %s\033[0m\n\n' "$LOG_FILE"
