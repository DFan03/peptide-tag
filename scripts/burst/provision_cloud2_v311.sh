#!/usr/bin/env bash
# Fastest one-command cloud1 -> cloud2 LAN provisioner for v3.1.1 production bundles.
# Usage:
#   bash scripts/burst/provision_cloud2_v311.sh <ssh_host> \
#     [--port 22] [--user root] [--identity-file PATH] \
#     [--wave 1|2|3|all] \
#     [--stage-dir <DATA_ROOT>/cloud2_stage_v311] \
#     [--remote-root /data] \
#     [--repo-dir <DATA_ROOT>/protein-design/peptide_tag] \
#     [--work-host work] [--prd-host HOST] \
#     [--alias-name cloud2] [--configure-ssh-alias] \
#     [--zstd-threads 8] [--min-free-gib 80] \
#     [--no-smoke] [--skip-rsync-test] [--dry-run] \
#     [--md-launch-cmd CMD]
set -euo pipefail

if [[ $# -lt 1 || "$1" == "-h" || "$1" == "--help" ]]; then
  sed -n "2,14p" "$0"
  exit 0
fi

SSH_HOST="$1"; shift
SSH_PORT=22
SSH_USER=""
IDENTITY_FILE=""
WAVE="all"
STAGE_DIR="<DATA_ROOT>/cloud2_stage_v311"
REMOTE_ROOT="/data"
REPO_DIR="<DATA_ROOT>/protein-design/peptide_tag"
WORK_HOST="work"
PRD_HOST=""
ALIAS_NAME="cloud2"
CONFIGURE_SSH_ALIAS=0
ZSTD_THREADS=8
MIN_FREE_GIB=80
RUN_SMOKE=1
SKIP_RSYNC_TEST=0
DRY_RUN=0
MD_LAUNCH_CMD=""
EXPECTED_GATES_VER="3.1.1"
EXPECTED_GATES_SHA_PREFIX="183776b2fa0c"
EXPECTED_GATES_SHA_FULL="183776b2fa0c3bf1aca2b308f7a77ad50ec0a3de5a396938e616433be5bdecfb"
ROSETTA_BUNDLE_LINK="/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --port) SSH_PORT="$2"; shift 2 ;;
    --user) SSH_USER="$2"; shift 2 ;;
    --identity-file) IDENTITY_FILE="$2"; shift 2 ;;
    --wave) WAVE="$2"; shift 2 ;;
    --stage-dir) STAGE_DIR="$2"; shift 2 ;;
    --remote-root) REMOTE_ROOT="$2"; shift 2 ;;
    --repo-dir) REPO_DIR="$2"; shift 2 ;;
    --work-host) WORK_HOST="$2"; shift 2 ;;
    --prd-host) PRD_HOST="$2"; shift 2 ;;
    --alias-name) ALIAS_NAME="$2"; shift 2 ;;
    --configure-ssh-alias) CONFIGURE_SSH_ALIAS=1; shift ;;
    --zstd-threads) ZSTD_THREADS="$2"; shift 2 ;;
    --min-free-gib) MIN_FREE_GIB="$2"; shift 2 ;;
    --no-smoke) RUN_SMOKE=0; shift ;;
    --skip-rsync-test) SKIP_RSYNC_TEST=1; shift ;;
    --dry-run) DRY_RUN=1; shift ;;
    --md-launch-cmd) MD_LAUNCH_CMD="$2"; shift 2 ;;
    *) echo "ERROR: Unknown argument: $1" >&2; exit 2 ;;
  esac
done

case "${WAVE}" in
  1|2|3|all) ;;
  *) echo "ERROR: --wave must be 1, 2, 3, or all (got: ${WAVE})" >&2; exit 2 ;;
esac

SSH_OPTS=(
  -c aes128-gcm@openssh.com
  -o BatchMode=yes
  -o StrictHostKeyChecking=accept-new
  -o ConnectTimeout=15
  -o ServerAliveInterval=30
  -p "${SSH_PORT}"
)
[[ -n "${IDENTITY_FILE}" ]] && SSH_OPTS+=(-i "${IDENTITY_FILE}")
TARGET="${SSH_HOST}"
[[ -n "${SSH_USER}" ]] && TARGET="${SSH_USER}@${SSH_HOST}"

need_wave() {
  local w="$1"
  [[ "${WAVE}" == "all" || "${WAVE}" == "${w}" ]]
}

check_stage_file() {
  local f="$1"
  [[ -f "${STAGE_DIR}/${f}" ]] || { echo "ERROR: Missing ${STAGE_DIR}/${f}" >&2; exit 3; }
}

if need_wave 1; then
  for f in wave1_mtgase_md.tar.zst wave1_openmm_mdtraj.tar.zst wave1_v311_repo.tar.zst wave1_reference.tar.zst; do
    check_stage_file "${f}"
  done
fi
if need_wave 2; then
  for f in wave2_mpnn_env.tar.zst wave2_mpnn_tools_weights.tar.zst wave2_rosetta_min.tar.zst wave2_mtgase_prep.tar.zst wave2_w10o_unused.tar.zst; do
    check_stage_file "${f}"
  done
fi
if need_wave 3; then
  for f in wave3_af3_env.tar.zst wave3_af3_code_weights_cache.tar.zst; do
    check_stage_file "${f}"
  done
fi

upsert_ssh_alias_py() {
  local cfg_path="$1"
  python3 - "$cfg_path" "$ALIAS_NAME" "$SSH_HOST" "$SSH_PORT" "$SSH_USER" "$IDENTITY_FILE" <<'PY'
import os, re, sys
cfg_path, alias, host, port, user, ident = sys.argv[1:7]
cfg_path = os.path.expanduser(cfg_path)
os.makedirs(os.path.dirname(cfg_path), exist_ok=True)
lines = [
    f"Host {alias}",
    f"    HostName {host}",
    f"    Port {port}",
]
if user:
    lines.append(f"    User {user}")
if ident:
    lines.append(f"    IdentityFile {ident}")
lines.extend([
    "    StrictHostKeyChecking accept-new",
    "    ServerAliveInterval 30",
    "    ServerAliveCountMax 4",
])
block = "\n".join(lines) + "\n"
begin = f"# BEGIN MANAGED {alias}"
end = f"# END MANAGED {alias}"
managed = f"{begin}\n{block}{end}\n"
if os.path.exists(cfg_path):
    text = open(cfg_path, encoding="utf-8").read()
else:
    text = ""
pat = re.compile(rf"(?ms)^{re.escape(begin)}\n.*?^{re.escape(end)}\n?")
if pat.search(text):
    new_text = pat.sub(managed, text, count=1)
else:
    sep = "" if (not text or text.endswith("\n")) else "\n"
    sep2 = "" if not text else "\n"
    new_text = text + sep + sep2 + managed
with open(cfg_path, "w", encoding="utf-8") as fh:
    fh.write(new_text)
os.chmod(cfg_path, 0o600)
print(f"UPSERT_SSH_ALIAS {alias} -> {host}:{port} in {cfg_path}")
PY
}

upsert_remote_ssh_alias() {
  local dest_host="$1"
  ssh -o BatchMode=yes -o ConnectTimeout=15 "${dest_host}" python3 - "$ALIAS_NAME" "$SSH_HOST" "$SSH_PORT" "$SSH_USER" "$IDENTITY_FILE" <<'PY'
import os, re, sys
alias, host, port, user, ident = sys.argv[1:6]
cfg_path = os.path.expanduser("~/.ssh/config")
os.makedirs(os.path.dirname(cfg_path), exist_ok=True)
lines = [
    f"Host {alias}",
    f"    HostName {host}",
    f"    Port {port}",
]
if user:
    lines.append(f"    User {user}")
if ident:
    lines.append(f"    IdentityFile {ident}")
lines.extend([
    "    StrictHostKeyChecking accept-new",
    "    ServerAliveInterval 30",
    "    ServerAliveCountMax 4",
])
block = "\n".join(lines) + "\n"
begin = f"# BEGIN MANAGED {alias}"
end = f"# END MANAGED {alias}"
managed = f"{begin}\n{block}{end}\n"
if os.path.exists(cfg_path):
    text = open(cfg_path, encoding="utf-8").read()
else:
    text = ""
pat = re.compile(rf"(?ms)^{re.escape(begin)}\n.*?^{re.escape(end)}\n?")
if pat.search(text):
    new_text = pat.sub(managed, text, count=1)
else:
    sep = "" if (not text or text.endswith("\n")) else "\n"
    sep2 = "" if not text else "\n"
    new_text = text + sep + sep2 + managed
with open(cfg_path, "w", encoding="utf-8") as fh:
    fh.write(new_text)
os.chmod(cfg_path, 0o600)
print(f"UPSERT_REMOTE_SSH_ALIAS {alias} -> {host}:{port} in {cfg_path}")
PY
}

if [[ "${DRY_RUN}" -eq 1 ]]; then
  echo "[DRY_RUN] target=${TARGET} port=${SSH_PORT} wave=${WAVE} stage_dir=${STAGE_DIR} remote_root=${REMOTE_ROOT} repo_dir=${REPO_DIR} work_host=${WORK_HOST} prd_host=${PRD_HOST:-none} alias=${ALIAS_NAME} configure_ssh_alias=${CONFIGURE_SSH_ALIAS} min_free_gib=${MIN_FREE_GIB} zstd_threads=${ZSTD_THREADS} smoke=${RUN_SMOKE} rsync_test=$((1 - SKIP_RSYNC_TEST))"
  echo "[DRY_RUN] rosetta_bundle_symlink=${ROSETTA_BUNDLE_LINK} -> ${REMOTE_ROOT}/tools/rosetta"
  echo "[DRY_RUN] compat_symlinks: qm_dft->mtgase_prep, <USER>/pd/{weights,tools}, <USER>/peptide_tag/{scripts,config,docs}"
  echo "[DRY_RUN] sshd: MaxStartups 100:30:200 + reload; git_anchor_sha=${EXPECTED_GATES_SHA_FULL}"
  need_wave 1 && echo "[DRY_RUN] wave1 -> mtgase_md, openmm_mdtraj, v311_repo, reference"
  need_wave 2 && echo "[DRY_RUN] wave2 -> mpnn_env, mpnn_tools_weights, rosetta_min, mtgase_prep, w10o_unused"
  need_wave 3 && echo "[DRY_RUN] wave3 -> af3_env, af3_code_weights_cache"
  [[ -n "${MD_LAUNCH_CMD}" ]] && echo "[DRY_RUN] md_launch_cmd=${MD_LAUNCH_CMD}"
  exit 0
fi

# Stream one local .tar.zst archive directly into remote extraction directory (zero double-disk staging!)
stream_extract() {
  local archive="$1"
  local dest_dir="$2"
  local t0 t1
  t0=$(date +%s)
  echo "  [STREAM] ${archive} -> ${TARGET}:${dest_dir}"
  ssh "${SSH_OPTS[@]}" "${TARGET}" "set -euo pipefail; mkdir -p '${dest_dir}'; zstd -dc | tar -xf - -C '${dest_dir}'" < "${STAGE_DIR}/${archive}"
  t1=$(date +%s)
  echo "  [DONE]   ${archive} in $((t1 - t0))s"
}

T_ALL0=$(date +%s)

echo "[PREP] Checking root/sudo, disk (>= ${MIN_FREE_GIB} GiB), zstd/rsync, sshd MaxStartups, and compatibility symlinks on ${TARGET}..."
ssh "${SSH_OPTS[@]}" "${TARGET}" "set -euo pipefail
  SUDO=''
  if [[ \$(id -u) -ne 0 ]]; then
    if command -v sudo >/dev/null 2>&1 && sudo -n true >/dev/null 2>&1; then
      SUDO='sudo -n'
    else
      echo 'ERROR_NO_ROOT_OR_SUDO: target requires root or passwordless sudo for /opt/soft and /etc/ssh/sshd_config' >&2
      exit 6
    fi
  fi

  if ! command -v zstd >/dev/null 2>&1; then
    if command -v apt-get >/dev/null 2>&1; then
      echo '[PREP] Installing zstd via apt-get...'
      \${SUDO} env DEBIAN_FRONTEND=noninteractive apt-get update -qq && \${SUDO} env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq zstd >/dev/null
    else
      echo 'ERROR_MISSING_ZSTD: install zstd on target host first' >&2
      exit 4
    fi
  fi
  if ! command -v rsync >/dev/null 2>&1; then
    if command -v apt-get >/dev/null 2>&1; then
      echo '[PREP] Installing rsync via apt-get...'
      \${SUDO} env DEBIAN_FRONTEND=noninteractive apt-get update -qq && \${SUDO} env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq rsync >/dev/null
    else
      echo 'ERROR_MISSING_RSYNC: install rsync on target host first' >&2
      exit 5
    fi
  fi

  \${SUDO} mkdir -p '${REMOTE_ROOT}'
  AVAIL_BYTES=\$(df -PB1 '${REMOTE_ROOT}' | awk 'NR==2 {print \$4}')
  MIN_BYTES=\$((${MIN_FREE_GIB} * 1024 * 1024 * 1024))
  echo \"REMOTE_ROOT_AVAIL_BYTES=\${AVAIL_BYTES} MIN_BYTES=\${MIN_BYTES}\"
  if [[ -z \"\${AVAIL_BYTES}\" || \"\${AVAIL_BYTES}\" -lt \"\${MIN_BYTES}\" ]]; then
    echo \"ERROR_LOW_DISK: ${REMOTE_ROOT} has \${AVAIL_BYTES:-0} bytes free (< ${MIN_FREE_GIB} GiB)\" >&2
    exit 7
  fi

  mkdir -p \
    '${REMOTE_ROOT}/miniforge3/envs' \
    '${REMOTE_ROOT}/tools' \
    '${REMOTE_ROOT}/weights' \
    '${REMOTE_ROOT}/cache/hf' \
    '${REMOTE_ROOT}/<USER>/pd' \
    '${REMOTE_ROOT}/<USER>/peptide_tag/runs' \
    '${REMOTE_ROOT}/<USER>/tmp' \
    '${REPO_DIR}'

  # Canonical compatibility symlinks
  ln -sfn '${REMOTE_ROOT}/miniforge3' '${REMOTE_ROOT}/<USER>/miniforge3'
  ln -sfn '${REMOTE_ROOT}/cache/hf' '${REMOTE_ROOT}/<USER>/hf_cache'
  ln -sfn '${REMOTE_ROOT}/miniforge3/envs/mtgase_prep' '${REMOTE_ROOT}/miniforge3/envs/qm_dft'
  ln -sfn '${REMOTE_ROOT}/weights' '${REMOTE_ROOT}/<USER>/pd/weights'
  ln -sfn '${REMOTE_ROOT}/tools' '${REMOTE_ROOT}/<USER>/pd/tools'

  # Full Rosetta bundle root symlink (NOT just main/ — preserves syslib OpenMPI/PMIx resolution!)
  \${SUDO} mkdir -p /opt/soft/rosetta
  if [[ -d '${ROSETTA_BUNDLE_LINK}' && ! -L '${ROSETTA_BUNDLE_LINK}' ]]; then
    if [[ -z \"\$(ls -A '${ROSETTA_BUNDLE_LINK}' 2>/dev/null)\" ]]; then
      \${SUDO} rmdir '${ROSETTA_BUNDLE_LINK}'
    else
      echo 'ERROR_ROSETTA_BUNDLE_DIR_NOT_SYMLINK: remove or move existing directory ${ROSETTA_BUNDLE_LINK}' >&2
      exit 8
    fi
  fi
  \${SUDO} ln -sfn '${REMOTE_ROOT}/tools/rosetta' '${ROSETTA_BUNDLE_LINK}'

  # Raise sshd MaxStartups to prevent fan-out rsync/SSH drops during 8-GPU sharding
  if [[ -f /etc/ssh/sshd_config ]]; then
    if \${SUDO} grep -qE '^[#[:space:]]*MaxStartups[[:space:]]+' /etc/ssh/sshd_config; then
      \${SUDO} sed -i -E 's|^[#[:space:]]*MaxStartups[[:space:]]+.*|MaxStartups 100:30:200|' /etc/ssh/sshd_config
    else
      printf '\nMaxStartups 100:30:200\n' | \${SUDO} tee -a /etc/ssh/sshd_config >/dev/null
    fi
    if command -v sshd >/dev/null 2>&1; then
      \${SUDO} sshd -t
    fi
    if command -v systemctl >/dev/null 2>&1 && systemctl is-active ssh >/dev/null 2>&1; then
      \${SUDO} systemctl reload ssh
    elif command -v systemctl >/dev/null 2>&1 && systemctl is-active sshd >/dev/null 2>&1; then
      \${SUDO} systemctl reload sshd
    elif command -v service >/dev/null 2>&1; then
      \${SUDO} service ssh reload || \${SUDO} service sshd reload || true
    fi
    echo 'SSHD_MAXSTARTUPS_OK'
  fi
  df -h '${REMOTE_ROOT}'
"

# Ensure <CONTROL_HOST> + work public keys are authorized on cloud2 (if present on seed host)
if [[ -f "${HOME}/.ssh/authorized_keys" ]]; then
  echo "[SSH] Syncing authorized_keys (<CONTROL_HOST>/work) to ${TARGET} (idempotent append)..."
  ssh "${SSH_OPTS[@]}" "${TARGET}" "set -euo pipefail
    mkdir -p ~/.ssh && chmod 700 ~/.ssh && touch ~/.ssh/authorized_keys && chmod 600 ~/.ssh/authorized_keys
    while IFS= read -r key; do
      [[ -z \"\$key\" ]] && continue
      grep -qxF \"\$key\" ~/.ssh/authorized_keys || printf '%s\n' \"\$key\" >> ~/.ssh/authorized_keys
    done
  " < "${HOME}/.ssh/authorized_keys"
fi

if [[ "${CONFIGURE_SSH_ALIAS}" -eq 1 ]]; then
  echo "[SSH] Upserting Host ${ALIAS_NAME} in local, work, and optional <CONTROL_HOST> SSH configs..."
  upsert_ssh_alias_py "${HOME}/.ssh/config"
  if [[ -n "${WORK_HOST}" ]]; then
    upsert_remote_ssh_alias "${WORK_HOST}"
  fi
  if [[ -n "${PRD_HOST}" ]]; then
    upsert_remote_ssh_alias "${PRD_HOST}"
  else
    echo "[SSH] NOTE: pass --prd-host <alias> or manually add Host ${ALIAS_NAME} (${SSH_HOST}:${SSH_PORT}) to <CONTROL_HOST>:~/.ssh/config"
  fi
fi

# Hard-gated live work <- cloud2 rsync probe (fail non-zero if work cannot pull from cloud2!)
if [[ "${SKIP_RSYNC_TEST}" -eq 0 ]]; then
  if [[ -z "${WORK_HOST}" ]]; then
    echo "ERROR_RSYNC_PROBE_NO_WORK_HOST: --work-host is required unless --skip-rsync-test is set" >&2
    exit 9
  fi
  echo "[RSYNC] Hard-gated live ${WORK_HOST} <- ${TARGET} rsync probe..."
  PROBE_TOKEN="c2_ok_$$_$(date +%s)"
  PROBE_REMOTE="${REMOTE_ROOT}/<USER>/tmp/c2_probe_${PROBE_TOKEN}.txt"
  PROBE_WORK_LOCAL="<DATA_ROOT>/tmp/c2_probe_${PROBE_TOKEN}.txt"
  ssh "${SSH_OPTS[@]}" "${TARGET}" "mkdir -p '${REMOTE_ROOT}/<USER>/tmp' && printf '%s\n' '${PROBE_TOKEN}' > '${PROBE_REMOTE}'"
  RSYNC_SSH_CMD="ssh -o BatchMode=yes -o StrictHostKeyChecking=accept-new -o ConnectTimeout=15 -p ${SSH_PORT}"
  if ! ssh -o BatchMode=yes -o ConnectTimeout=15 "${WORK_HOST}" \
      "set -euo pipefail; mkdir -p <DATA_ROOT>/tmp; rsync -a -e '${RSYNC_SSH_CMD}' '${TARGET}:${PROBE_REMOTE}' '${PROBE_WORK_LOCAL}'; GOT=\$(cat '${PROBE_WORK_LOCAL}'); test \"\${GOT}\" = '${PROBE_TOKEN}'; rm -f '${PROBE_WORK_LOCAL}'"; then
    ssh "${SSH_OPTS[@]}" "${TARGET}" "rm -f '${PROBE_REMOTE}'" || true
    echo "ERROR_RSYNC_PROBE_FAILED: ${WORK_HOST} cannot rsync from ${TARGET}:${PROBE_REMOTE}" >&2
    exit 10
  fi
  ssh "${SSH_OPTS[@]}" "${TARGET}" "rm -f '${PROBE_REMOTE}'" || true
  echo "  [RSYNC] ${WORK_HOST} <- ${TARGET} OK (token=${PROBE_TOKEN})"
fi

# ========================
# WAVE 1: Instant MD Boot
# ========================
if need_wave 1; then
  T_W1=$(date +%s)
  echo "[WAVE 1] Streaming instant MD backfill bundles (parallel-safe streams)..."
  stream_extract wave1_mtgase_md.tar.zst "${REMOTE_ROOT}/miniforge3/envs" &
  P1=$!
  stream_extract wave1_openmm_mdtraj.tar.zst "${REMOTE_ROOT}" &
  P2=$!
  stream_extract wave1_v311_repo.tar.zst "${REPO_DIR}" &
  P3=$!
  stream_extract wave1_reference.tar.zst "${REMOTE_ROOT}/<USER>/peptide_tag" &
  P4=$!
  wait "${P1}" "${P2}" "${P3}" "${P4}"

  echo "[WAVE 1] Linking split repo root, verifying gates SHA-256, initializing clean git anchor, and checking symlinks..."
  ssh "${SSH_OPTS[@]}" "${TARGET}" "set -euo pipefail
    # Split repo root compatibility symlinks so <DATA_ROOT>/peptide_tag/{scripts,config,docs} resolve cleanly
    mkdir -p '${REMOTE_ROOT}/<USER>/peptide_tag'
    ln -sfn '${REPO_DIR}/scripts' '${REMOTE_ROOT}/<USER>/peptide_tag/scripts'
    ln -sfn '${REPO_DIR}/config' '${REMOTE_ROOT}/<USER>/peptide_tag/config'
    ln -sfn '${REPO_DIR}/docs' '${REMOTE_ROOT}/<USER>/peptide_tag/docs'

    SHA=\$(sha256sum '${REPO_DIR}/config/gates_v3_1_1_locked.yaml' | awk '{print \$1}')
    echo \"GATES_SHA256=\${SHA}\"
    [[ \"\${SHA}\" == '${EXPECTED_GATES_SHA_FULL}' ]] || { echo 'ERROR_GATES_SHA_MISMATCH' >&2; exit 11; }

    # Clean minimal git anchor for assert_gates_yaml_clean()
    cd '${REPO_DIR}'
    if [[ ! -d .git ]]; then
      git init -q
      git add config/gates_v3_1_1_locked.yaml
      git -c user.name=stage -c user.email=stage@local commit -qm lock311
      echo 'GIT_ANCHOR_CREATED=lock311'
    fi

    B_OMM=\$(find '${REMOTE_ROOT}/miniforge3/envs/openmm' -xtype l 2>/dev/null | wc -l)
    B_MD=\$(find '${REMOTE_ROOT}/miniforge3/envs/mtgase_md' -xtype l 2>/dev/null | wc -l)
    echo \"BROKEN_OPENMM=\${B_OMM} BROKEN_MTGASE_MD=\${B_MD}\"
    test \"\${B_OMM}\" -eq 0
    test \"\${B_MD}\" -eq 0
  "

  if [[ "${RUN_SMOKE}" -eq 1 ]]; then
    ssh "${SSH_OPTS[@]}" "${TARGET}" "set -euo pipefail
      export CUDA_VISIBLE_DEVICES=0
      export PYTHONPATH='${REPO_DIR}/scripts:${REPO_DIR}/scripts/r2_calibration:${REPO_DIR}/scripts/r1_final_sprints'
      export PYTHONDONTWRITEBYTECODE=1
      '${REMOTE_ROOT}/miniforge3/envs/mtgase_md/bin/python' -c \"
import openmm, pdbfixer, freesasa, Bio, numpy, scipy, v3_gates, build_ti_openmm
m = v3_gates.assert_gates_yaml_clean()
assert m['gates_version'] == '${EXPECTED_GATES_VER}' and m['gates_sha256'].startswith('${EXPECTED_GATES_SHA_PREFIX}'), m
p = openmm.Platform.getPlatformByName('CUDA')
print('WAVE1_MD_SMOKE_OK', openmm.__version__, p.getName(), m['gates_version'], m['gates_sha256'][:12])
\"
      '${REMOTE_ROOT}/miniforge3/envs/mtgase_md/bin/python' '${REPO_DIR}/scripts/r2_calibration/run_cloud_md_r2.py' --help >/dev/null
      '${REMOTE_ROOT}/miniforge3/envs/openmm/bin/python' -c \"import openmm, mdtraj, numpy; print('WAVE1_MDTRAJ_SMOKE_OK', mdtraj.__version__)\"
      '${REMOTE_ROOT}/miniforge3/envs/openmm/bin/python' '${REPO_DIR}/scripts/r1_final_sprints/strip_protein_dcd.py' --help >/dev/null
    "
  fi
  echo "[WAVE 1 READY] Completed in $(( $(date +%s) - T_W1 ))s — GPUs ready for MD backfill!"
  if [[ -n "${MD_LAUNCH_CMD}" ]]; then
    echo "[WAVE 1 LAUNCH] Starting MD backfill immediately: ${MD_LAUNCH_CMD}"
    ssh "${SSH_OPTS[@]}" "${TARGET}" "${MD_LAUNCH_CMD}"
  fi
fi

# ===============================================
# WAVE 2 (Step-1) + WAVE 3 (AF3) — Parallel Stream
# ===============================================
run_wave2() {
  local t_w2
  t_w2=$(date +%s)
  echo "[WAVE 2] Streaming Step-1 (MPNN + Rosetta + mtgase_prep + w10o_unused)..."
  stream_extract wave2_mpnn_env.tar.zst "${REMOTE_ROOT}"
  stream_extract wave2_mpnn_tools_weights.tar.zst "${REMOTE_ROOT}"
  stream_extract wave2_rosetta_min.tar.zst "${REMOTE_ROOT}"
  stream_extract wave2_mtgase_prep.tar.zst "${REMOTE_ROOT}"
  stream_extract wave2_w10o_unused.tar.zst "${REMOTE_ROOT}/<USER>"
  if [[ -f "${STAGE_DIR}/w10o_unused_manifest.json" ]]; then
    ssh "${SSH_OPTS[@]}" "${TARGET}" "mkdir -p '${REMOTE_ROOT}/<USER>/peptide_tag/runs/wave10o_unused_v311'; cat > '${REMOTE_ROOT}/<USER>/peptide_tag/runs/wave10o_unused_v311/w10o_unused_manifest.json'" < "${STAGE_DIR}/w10o_unused_manifest.json"
  fi
  ssh "${SSH_OPTS[@]}" "${TARGET}" "set -euo pipefail
    SUDO=''
    [[ \$(id -u) -eq 0 ]] || SUDO='sudo -n'
    \${SUDO} mkdir -p /opt/soft/rosetta
    \${SUDO} ln -sfn '${REMOTE_ROOT}/tools/rosetta' '${ROSETTA_BUNDLE_LINK}'
    ln -sfn '${REMOTE_ROOT}/miniforge3/envs/mtgase_prep' '${REMOTE_ROOT}/miniforge3/envs/qm_dft'
    mkdir -p '${REMOTE_ROOT}/<USER>/pd'
    ln -sfn '${REMOTE_ROOT}/weights' '${REMOTE_ROOT}/<USER>/pd/weights'
    ln -sfn '${REMOTE_ROOT}/tools' '${REMOTE_ROOT}/<USER>/pd/tools'
    for d in '${REMOTE_ROOT}/miniforge3/envs/mpnn' '${REMOTE_ROOT}/miniforge3/envs/mtgase_prep' '${REMOTE_ROOT}/tools/rosetta' '${REMOTE_ROOT}/tools/LigandMPNN' '${REMOTE_ROOT}/tools/ProteinMPNN' '${REMOTE_ROOT}/weights/mpnn'; do
      B=\$(find \"\$d\" -xtype l 2>/dev/null | wc -l)
      echo \"BROKEN_\$(basename \"\$d\")=\${B}\"
      test \"\${B}\" -eq 0
    done
  "
  if [[ "${RUN_SMOKE}" -eq 1 ]]; then
    ssh "${SSH_OPTS[@]}" "${TARGET}" "set -euo pipefail
      '${REMOTE_ROOT}/miniforge3/envs/mtgase_prep/bin/python' -c \"import propka, pdb2pqr, freesasa, Bio, pandas, scipy, numpy, requests, gemmi; print('WAVE2_MTGASE_PREP_SMOKE_OK')\"
      '${REMOTE_ROOT}/miniforge3/envs/qm_dft/bin/python' -c \"import propka; print('WAVE2_QM_DFT_SYMLINK_OK')\"
      '${REMOTE_ROOT}/miniforge3/envs/mpnn/bin/python' -c \"import torch, numpy; print('WAVE2_MPNN_SMOKE_OK', torch.__version__)\"
      '${ROSETTA_BUNDLE_LINK}/main/source/bin/rosetta_scripts.mpi.linuxgccrelease' -help >/dev/null
      echo 'WAVE2_ROSETTA_EXEC_OK'
    "
  fi
  echo "[WAVE 2 READY] Completed in $(( $(date +%s) - t_w2 ))s"
}

run_wave3() {
  local t_w3
  t_w3=$(date +%s)
  echo "[WAVE 3] Streaming AF3 env + code + weights + jax_cache..."
  stream_extract wave3_af3_env.tar.zst "${REMOTE_ROOT}"
  stream_extract wave3_af3_code_weights_cache.tar.zst "${REMOTE_ROOT}"
  ssh "${SSH_OPTS[@]}" "${TARGET}" "set -euo pipefail
    mkdir -p '${REMOTE_ROOT}/tools/alphafold3'
    ln -sfn '${REMOTE_ROOT}/weights/af3' '${REMOTE_ROOT}/tools/alphafold3/models'
    for d in '${REMOTE_ROOT}/miniforge3/envs/af3' '${REMOTE_ROOT}/tools/alphafold3' '${REMOTE_ROOT}/weights/af3'; do
      B=\$(find \"\$d\" -xtype l 2>/dev/null | wc -l)
      echo \"BROKEN_\$(basename \"\$d\")=\${B}\"
      test \"\${B}\" -eq 0
    done
    test -f '${REMOTE_ROOT}/tools/alphafold3/models/af3.bin'
  "
  if [[ "${RUN_SMOKE}" -eq 1 ]]; then
    ssh "${SSH_OPTS[@]}" "${TARGET}" "set -euo pipefail
      XLA_FLAGS='--xla_gpu_enable_triton_gemm=false' '${REMOTE_ROOT}/miniforge3/envs/af3/bin/python' -c \"import jax, alphafold3; print('WAVE3_AF3_SMOKE_OK', jax.__version__)\"
    "
  fi
  echo "[WAVE 3 READY] Completed in $(( $(date +%s) - t_w3 ))s"
}

if [[ "${WAVE}" == "all" ]]; then
  echo "[WAVES 2+3] Streaming Wave 2 and Wave 3 in parallel..."
  run_wave2 &
  PW2=$!
  run_wave3 &
  PW3=$!
  wait "${PW2}" "${PW3}"
elif [[ "${WAVE}" == "2" ]]; then
  run_wave2
elif [[ "${WAVE}" == "3" ]]; then
  run_wave3
fi

# Final overall symlink check on compatibility links
ssh "${SSH_OPTS[@]}" "${TARGET}" "set -euo pipefail
  for lk in '${REMOTE_ROOT}/<USER>/miniforge3' '${REMOTE_ROOT}/<USER>/hf_cache' '${REMOTE_ROOT}/<USER>/pd/weights' '${REMOTE_ROOT}/<USER>/pd/tools'; do
    test -e \"\$lk\" || { echo \"ERROR_BROKEN_SYMLINK: \$lk\" >&2; exit 20; }
  done
  if [[ -d '${REPO_DIR}/scripts' ]]; then
    for lk in '${REMOTE_ROOT}/<USER>/peptide_tag/scripts' '${REMOTE_ROOT}/<USER>/peptide_tag/config' '${REMOTE_ROOT}/<USER>/peptide_tag/docs'; do
      test -e \"\$lk\" || { echo \"ERROR_BROKEN_SYMLINK: \$lk\" >&2; exit 21; }
    done
  fi
  if [[ -d '${REMOTE_ROOT}/miniforge3/envs/mtgase_prep' ]]; then
    test -e '${REMOTE_ROOT}/miniforge3/envs/qm_dft/bin/python'
  fi
  if [[ -d '${REMOTE_ROOT}/tools/rosetta/main' ]]; then
    test -L '${ROSETTA_BUNDLE_LINK}' && test -e '${ROSETTA_BUNDLE_LINK}/main/source/bin/rosetta_scripts.mpi.linuxgccrelease'
  fi
  if [[ -d '${REMOTE_ROOT}/tools/alphafold3' ]]; then
    test -e '${REMOTE_ROOT}/tools/alphafold3/models/af3.bin'
  fi
"

echo "[ALL DONE] Provisioned ${TARGET} (wave=${WAVE}) in $(( $(date +%s) - T_ALL0 ))s"
