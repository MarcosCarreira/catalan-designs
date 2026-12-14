#!/bin/bash
# cloud_check.sh (14 Dec 2026) -- runs on a rented Linux server as root: AWS EC2 r7g.8xlarge (32 vCPU, 256 GiB, Graviton arm64),
# Ubuntu 24.04. On AWS log in as ubuntu, then 'sudo -i' to become root before running.
# Builds the part of OpenAI's 12 Dec Lean release that our CatalanExponent.lean needs, compiles that file and prints
# the axioms of its three theorems:
#   catalan_irrationality_exponent        (mu(G) = 2)
#   pi_log2_G_algebraicIndependent         (pi, log 2, G algebraically independent)
#   pi_log2_G_zeta3_algebraicIndependent   (pi, log 2, G, zeta(3) algebraically independent)
# Target for each: [propext, Classical.choice, Quot.sound].
#
# Expects in /root: math-main_20261213.zip (sha256 starts 988d73ba7e5de1ec) and CatalanExponent.lean (md5 6f65cc04).
# RUN (inside tmux, so a dropped connection does not stop it):   bash /root/cloud_check.sh
# No arguments; settings below. Uses all CPUs (rented machine). Log: /root/logs/cloud_check_<stamp>.log
# SAFETY: schedules a power-off 12 h after start (AUTO_SHUTDOWN_MIN); launch with Shutdown behavior = Terminate.
# TIME (estimate): 15 min setup and downloads; build 1-3 h; the four heavy modules alone may need 50+ GB each.
{  # one block: bash reads the whole script before running it
set -euo pipefail

ZIP=/root/math-main_20261213.zip
OURS=/root/CatalanExponent.lean
WORK=/root/work
WATCH_EVERY_MIN=5
WARN_MODULE_MIN=30
AUTO_SHUTDOWN_MIN=720   # safety: the machine powers off 12 h after start; with 'Shutdown behavior: Terminate' AWS then deletes it
HEAVY="OAI.NumberTheory.Transcendence.Deep.Absolute.PPOmegaAction OAI.NumberTheory.Transcendence.Deep.Absolute.PPProjective OAI.NumberTheory.Transcendence.Geo.Deligne.MixedLog OAI.NumberTheory.Transcendence.Geo.Katz.Fiber"
IMPORTS="OAI.NumberTheory.Transcendence.CurvePeriods.ApproximationAndSubspace OAI.NumberTheory.Transcendence.MixedTate.PeriodValues OAI.NumberTheory.Transcendence.MixedTate.Dirichlet.Index OAI.NumberTheory.Transcendence.Proofs.CurvePeriodFoundations OAI.NumberTheory.Transcendence.Proofs.PolynomialApproximation OAI.NumberTheory.Catalan.Main OAI.NumberTheory.Transcendence.MixedTate.NumericalPeriods OAI.NumberTheory.Transcendence.Proofs.CommonPeriodFields OAI.NumberTheory.Transcendence.MixedTate.OverOne OAI.NumberTheory.Transcendence.MixedTate.OneKummer OAI.NumberTheory.Transcendence.Shared.Logs OAI.NumberTheory.Transcendence.Shared.TatePi"

mkdir -p /root/logs
LOG=/root/logs/cloud_check_$(date +%Y%m%d_%H%M%S).log
exec > >(while IFS= read -r line; do printf '[%s] %s\n' "$(date '+%H:%M:%S')" "$line"; done | tee -a "$LOG") 2>&1
T0=$(date +%s)
echo "cloud_check.sh  log $LOG  CPUs $(nproc)  memory $(awk '/MemTotal/{printf "%.0f GB", $2/1048576}' /proc/meminfo)"
[ -f "$ZIP" ] || { echo "missing $ZIP"; exit 1; }
[ -f "$OURS" ] || { echo "missing $OURS"; exit 1; }
echo "zip sha256 $(sha256sum "$ZIP" | cut -c1-16) (expected 988d73ba7e5de1ec);  CatalanExponent.lean md5 $(md5sum "$OURS" | cut -c1-8) (expected 6f65cc04)"

shutdown -h +"$AUTO_SHUTDOWN_MIN" "cloud_check.sh safety shutdown" >/dev/null 2>&1 \
  && echo "SAFETY: machine powers off at $(date -d "+$AUTO_SHUTDOWN_MIN min" '+%H:%M UTC %d %b') (12 h). Cancel with: shutdown -c" \
  || echo "WARNING: could not schedule the safety shutdown; terminate the instance by hand"

echo "=== stage 1/5: system packages"
export DEBIAN_FRONTEND=noninteractive
apt-get update -qq
apt-get install -y -qq curl git ca-certificates build-essential unzip procps >/dev/null

echo "=== stage 2/5: Lean installer (elan)"
export PATH=/root/.elan/bin:$PATH
command -v elan >/dev/null || curl -sSfL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh | sh -s -- -y --default-toolchain none

echo "=== stage 3/5: unpack the lean/ folder of the release"
if [ ! -f "$WORK/.unzip_done" ]; then
  rm -rf "$WORK"; mkdir -p "$WORK"
  unzip -q -o "$ZIP" 'math-main/lean/*' -d "$WORK"
  touch "$WORK/.unzip_done"
fi
cd "$WORK/math-main/lean"
echo "sources: $(find . -name '*.lean' | wc -l) .lean files; toolchain $(cat lean-toolchain)"
cp "$OURS" CatalanExponent.lean

echo "=== stage 4/5: dependencies (lake update applies the release's patches), Mathlib cache, build"
if [ ! -d .lake/packages/mathlib ]; then lake update; fi
lake exe cache get

# watchdog: one line per running Lean process every WATCH_EVERY_MIN minutes (minutes, own share of memory), WARNING
# lines when a module passes WARN_MODULE_MIN minutes, and the machine's memory in use
( set +e
  while true; do
    sleep $((WATCH_EVERY_MIN*60))
    n=0; tot=0
    for pid in $(pgrep -f '/bin/lean ' 2>/dev/null); do
      f=$(tr '\0' ' ' < /proc/$pid/cmdline 2>/dev/null | grep -oE '[^ ]+\.lean' | grep -v '^-' | head -1)
      [ -n "$f" ] || continue
      m=${f#$WORK/math-main/lean/}; m=${m%.lean}; m=${m//\//.}
      pss=$(awk '/^Pss:/{print $2}' /proc/$pid/smaps_rollup 2>/dev/null); pss=${pss:-0}
      et=$(ps -o etimes= -p $pid 2>/dev/null | tr -d ' '); et=${et:-0}
      n=$((n+1)); tot=$((tot+pss))
      echo "WATCH $m: $((et/60)) min, $(awk -v k=$pss 'BEGIN{printf "%.1f", k/1048576}') GB"
      if [ "$et" -gt $((WARN_MODULE_MIN*60)) ]; then echo "WARNING: $m has been compiling for $((et/60)) min"; fi
    done
    echo "WATCH: $n Lean processes, $(awk -v k=$tot 'BEGIN{printf "%.1f", k/1048576}') GB; machine: $(free -g | awk '/Mem:/{print $3" of "$2" GB used"}')"
  done ) &
WATCHER=$!
trap 'kill $WATCHER 2>/dev/null || true' EXIT

for m in $HEAVY; do
  echo "--- heavy module $m, built alone first"
  lake build "$m" 2>&1 | grep -vE 'has local changes' | tail -n 5 || true
done
ROUNDS=4; build_ok=0
for round in $(seq 1 $ROUNDS); do
  echo "=== build of the imports (round $round of $ROUNDS)"
  if lake build $IMPORTS 2>&1 | grep -vE 'has local changes' | tee /tmp/build_round.out; then
    if ! grep -q '✖' /tmp/build_round.out; then build_ok=1; break; fi
  fi
  failed=$(grep -oE '✖ \[[0-9]+/[0-9]+\] Building [A-Za-z0-9_.]+' /tmp/build_round.out | awk '{print $NF}' | sort -u || true)
  echo "=== round $round failed; modules: $(echo $failed)"
  for m in $failed; do echo "--- building $m alone"; lake build "$m" 2>&1 | tail -n 5 || true; done
done
[ "$build_ok" = "1" ] || { echo "=== BUILD OF IMPORTS FAILED after $ROUNDS rounds"; exit 1; }

echo "=== stage 5/5"
echo "=== RESULT: compiling CatalanExponent.lean (errors, then the axioms)"
lake env lean CatalanExponent.lean || echo "=== CatalanExponent.lean did not compile (errors above)"
echo "=== end of result  (total $(( ($(date +%s)-T0)/60 )) min)"
echo "Copy the RESULT block now (the safety shutdown deletes the machine and this log). Then TERMINATE the instance in the EC2 console (Instance state > Terminate); a stopped instance still pays for its disk."
exit 0
}
