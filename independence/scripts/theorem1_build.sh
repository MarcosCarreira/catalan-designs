#!/bin/bash
# theorem1_build.sh (14 Dec 2026) -- formal check of Theorem 1 (pi, log 2, G algebraically independent) and of
# mu(G) = 2: builds what CatalanExponent.lean imports inside OpenAI's release, step by step, then compiles our file,
# prints the axioms and rechecks with leanchecker. Supersedes ppomega_bisect.sh (diagnostic runs, kept for the record).
# Runs on the AWS instance as root (r7g.8xlarge, 32 vCPU, 247 GB; shutdown behavior = Stop), after cloud_check.sh
# has unpacked the release in /root/work. Unattended; powers the machine off at the end.
#
# Risk map (read from the sources, 14 Dec; details in notes/catalan_irrationality_20261006.md):
#   * 4758 release modules are imported. 39 declarations raise maxHeartbeats (all >= 450000).
#   * 22 modules lie downstream of the four modules that failed on the Mac; they have never been compiled anywhere:
#       PPOmegaAction (patched: three unused lemmas removed; 1.3 min, 3.6 GB), PPProjective (openView_snJ, 1.2M;
#       kernel-heavy, 38 GB at 8 min and climbing), UnitComparison (witness_unit, 1.0M), RelayEval (Supplies.ticket,
#       1.2M), Reflect (ticket, 1.2M), MixedLog (built 14 Dec, 37.7 GB), Fiber (built 14 Dec, 52.9 GB), and 15
#       modules with default limits.
#   * The other 25 raised-limit modules are not downstream of those four; on the Mac (13 Dec) they compiled with 32 GB.
# Steps (each is one `lake build` with its own time limit; one Lean process may use up to PROC_CAP_GB; the memory of
# every Lean process above 10 GB is logged per minute; the run stops at the first failed step):
#   0  preflight (about 3 min): a Mathlib-only file with G_summable/G_hasSum (must compile, else stop); the instance
#      check at Mathlib level; leanchecker found and run on that file (informational).
#   1  the 25 raised-limit modules outside the downstream set, one at a time, in dependency order (STEP_MIN each)
#   2  bulk: the 11 imports of CatalanExponent.lean that are not downstream (BULK_MIN)
#   3  the 22 downstream modules one at a time, in dependency order (HEAVY_MIN for the four heavy ones, STEP_MIN else)
#   4  TrivialIndex (imported for zeta(3)); CatalanExponent.lean (version c208a7f6) -> olean; axioms; leanchecker on it and on the two Deep.Absolute
#      modules; leanchecker --fresh on it (FRESH_MIN)
#   End: RESULT to /home/ubuntu/RESULT.txt; power-off POWER_OFF_MIN minutes later. Rerunning resumes (lake skips
#   what is built).
# RUN (inside tmux):  bash /root/theorem1_build.sh        No arguments.  Log: /root/logs/theorem1_build_<stamp>.log
# READ LATER:         ssh -i ~/Downloads/lean-key.pem ubuntu@IP "cat RESULT.txt"
# TIME: unknown; most likely 3-5 h. The limits are safety stops (the run ends at the first failed or timed-out step):
#       STEP_MIN per module step (the first steps also build their not-yet-built dependencies), HEAVY_MIN for the four
#       heavy downstream modules, BULK_MIN for step 2, FRESH_MIN for leanchecker --fresh.
{
set -uo pipefail
SRC=/root/work/math-main/lean
BK=/root/patch_backup
OUT=/root/t1build
UPLOAD=/root/CatalanExponent.lean
RESULT=/home/ubuntu/RESULT.txt
T=OAI.NumberTheory.Transcendence
OMEGA=OAI/NumberTheory/Transcendence/Deep/Absolute/PPOmegaAction.lean; OMEGA_MD5=ccd66d1011aadcc8703622149382cf57
PROJ=OAI/NumberTheory/Transcendence/Deep/Absolute/PPProjective.lean;   PROJ_MD5=16867564838b41d4576220a9855482dd
OURS_MD5=c208a7f6af443d01b7db12e560ea3951
PROC_CAP_GB=235
STEP_MIN=90
HEAVY_MIN=150
BULK_MIN=240
FRESH_MIN=120
POWER_OFF_MIN=10
START_STEP=1      # first step to run; 4 skips steps 1-3 when they were built by an earlier run on the same disk (as in the run of 14 Dec 2026)
HEAVY="$T.Deep.Absolute.PPProjective $T.Deep.Absolute.UnitComparison $T.Deep.Frob.RelayEval $T.Deep.Relative.Reflect"
STEP1="$T.Curves.Cobar.Relative $T.Deep.Frob.Model $T.Deep.Lisse.EtFieldPath $T.Deep.ProjectiveLine.AcyclicSmooth $T.Deep.TraySh.OmegaReduction $T.Deep.Weil.NodeCone $T.Eff.MvPolynomial $T.Exponential.Braid.Scene $T.Geo.An.StalkQuot $T.Geo.Betti.ZoneSupport $T.Geo.PD.ProbeAPI $T.Geo.Point.ExtGeom $T.Geo.Proj.RelMat $T.Geo.QC.PSpaceProof $T.Geo.Scheme.Normalize $T.MixedTate.LoopD.Scales $T.MixedTate.MT.Base $T.MumfordTate.H.AJGeomEtale $T.Deep.Frob.Evaluation $T.Deep.Frob.View $T.Deep.Lisse.CellArch $T.Deep.Relative.ChartModel $T.MumfordTate.M.MarkArchMarker $T.MumfordTate.Realization.EtTrans $T.Deep.Frob.Relay"
STEP2="$T.CurvePeriods.ApproximationAndSubspace $T.MixedTate.PeriodValues $T.MixedTate.Dirichlet.Index $T.Proofs.CurvePeriodFoundations $T.Proofs.PolynomialApproximation OAI.NumberTheory.Catalan.Main $T.MixedTate.NumericalPeriods $T.MixedTate.OverOne $T.MixedTate.OneKummer $T.Shared.Logs $T.Shared.TatePi"
STEP3="$T.Deep.Absolute.PPOmegaAction $T.Deep.Absolute.Comparison $T.Deep.Absolute.ComparisonProof $T.Deep.Absolute.PPProjective $T.Deep.Absolute.Single $T.Deep.Absolute.UnitComparison $T.Deep.Frob.RelayEval $T.Deep.Frob.AssemblyProof $T.Deep.Relative.Reflect $T.Deep.Relative.Assembly $T.Geo.Deligne.MixedLog $T.Geo.Deligne.MixedAssembly $T.Geo.Katz.Fiber $T.Geo.Katz.Center $T.Geo.Katz.GAGA $T.Geo.Katz.Conclusion $T.MumfordTate.G.TheoremG $T.MumfordTate.G.TheoremB $T.MumfordTate.G.TheoremD $T.MumfordTate.G.Assembly $T.Proofs.GeometricPeriodFields $T.Proofs.CommonPeriodFields"
export PATH=/root/.elan/bin:$PATH

mkdir -p /root/logs "$OUT/steps" "$OUT/olean" "$OUT/pre"
STAMP=$(date +%Y%m%d_%H%M%S)
LOG=/root/logs/theorem1_build_$STAMP.log
exec > >(while IFS= read -r line; do printf '[%s] %s\n' "$(date '+%H:%M:%S')" "$line"; done | tee -a "$LOG") 2>&1
SUM=$OUT/summary.txt; FIN=$OUT/final.txt
finish() {   # $1 = reason
  echo "=== $1"
  { echo "theorem1_build.sh run $STAMP (log $LOG): $1"; cat "$SUM"; [ -f "$FIN" ] && cat "$FIN"; } > "$RESULT"; chmod 644 "$RESULT"
  echo "=== RESULT"; cat "$RESULT"
  echo "=== RESULT also in $RESULT. Machine powers off in $POWER_OFF_MIN min (cancel: shutdown -c)."
  [ -n "${WD:-}" ] && kill "$WD" 2>/dev/null
  shutdown -h +$POWER_OFF_MIN "theorem1_build.sh finished" >/dev/null 2>&1
  exit 0
}
echo "theorem1_build.sh  log $LOG  CPUs $(nproc)  memory $(awk '/MemTotal/{printf "%.0f GB", $2/1048576}' /proc/meminfo)"
printf '%-52s %-8s %6s %8s  %s\n' step result min peak_GB "largest module / first error" > "$SUM"; : > "$FIN"

# ---------- checks and patch
if pgrep -f '[/]bin/lean ' >/dev/null; then echo "STOP: other Lean processes are running:"; pgrep -af '[/]bin/lean ' | cut -c1-160; exit 1; fi
[ -d "$SRC" ] || { echo "STOP: $SRC missing (run cloud_check.sh once first)"; exit 1; }
mkdir -p "$BK"
for f in "$OMEGA" "$PROJ"; do [ -f "$BK/$(basename $f)" ] || cp "$SRC/$f" "$BK/"; done
for pair in "$BK/PPOmegaAction.lean:$OMEGA_MD5" "$BK/PPProjective.lean:$PROJ_MD5" "$UPLOAD:$OURS_MD5"; do
  f=${pair%%:*}; want=${pair##*:}; got=$(md5sum "$f" 2>/dev/null | cut -d' ' -f1)
  echo "$(basename $f) md5 $got (expected $want)"; [ "$got" = "$want" ] || { echo "STOP: $f missing or different"; exit 1; }
done
cp "$UPLOAD" "$SRC/CatalanExponent.lean"
python3 -I - "$BK/PPOmegaAction.lean" "$SRC/$OMEGA" <<'PY'
import sys
src, dst = sys.argv[1:3]
L = open(src, encoding='utf-8').read().split('\n')
assert L[67].startswith('set_option maxHeartbeats') and L[68].startswith('lemma trunc_preserves')
assert L[82].startswith('lemma basic_preserves') and L[85].startswith('private lemma rg_toTrunc_cut')
assert L[90].startswith('set_option maxHeartbeats') and L[91].startswith('lemma snTruncate_zero') and L[97].startswith('lemma snBasic_qiso')
open(dst, 'w', encoding='utf-8').write('\n'.join(L[:67] + L[82:85] + L[97:]))
PY
[ $? -eq 0 ] || { echo "STOP: could not patch PPOmegaAction"; exit 1; }
cp "$BK/PPProjective.lean" "$SRC/$PROJ"
{ echo "PATCH: PPOmegaAction.lean without trunc_preserves, rg_toTrunc_cut, snTruncate_zero (used nowhere in the release); md5 $(md5sum $SRC/$OMEGA | cut -c1-8)"
  echo "       all other files as released (PPProjective md5 $(md5sum $SRC/$PROJ | cut -c1-8)); originals in $BK"; } >> "$FIN"
cat "$FIN"
cd "$SRC"

# ---------- watchdog: every minute, memory of Lean processes above 10 GB (to the current step's sample file); kill above the cap
( set +e; while true; do sleep 60
    cur=$(cat "$OUT/current" 2>/dev/null)
    for pid in $(pgrep -f '[/]bin/lean '); do
      k=$(awk '/^Pss:/{print $2}' /proc/$pid/smaps_rollup 2>/dev/null); k=${k:-0}
      [ $k -gt $((10*1048576)) ] || continue
      m=$(tr '\0' ' ' < /proc/$pid/cmdline 2>/dev/null | grep -oE '[^ ]+\.lean' | head -1); m=${m#./}; m=${m##*/lean/}
      et=$(ps -o etimes= -p $pid 2>/dev/null | tr -d ' ')
      echo "$m $k" >> "$OUT/steps/$cur.samples"
      echo "   .. $m: $(awk -v k=$k 'BEGIN{printf "%.1f", k/1048576}') GB, $(( ${et:-0}/60 )) min; machine $(free -g | awk '/Mem:/{print $3}') GB used"
      if [ $k -gt $((PROC_CAP_GB*1048576)) ]; then kill $pid; echo "KILLED (over ${PROC_CAP_GB} GB): $m" | tee -a "$FIN"; fi
    done
  done ) &
WD=$!

# step <name> <limit_min> <targets...>: one lake build; one summary line; returns lake's status
step() {
  local name=$1 lim=$2; shift 2
  local t0 rc mins res peak big err
  echo "$name" > "$OUT/current"; : > "$OUT/steps/$name.samples"
  echo "--- $name (limit $lim min): lake build $(echo "$@" | sed "s/$T\.//g" | cut -c1-200)"
  t0=$(date +%s)
  timeout "${lim}m" lake build "$@" > "$OUT/steps/$name.out" 2>&1; rc=$?
  mins=$(awk -v s=$(( $(date +%s)-t0 )) 'BEGIN{printf "%.1f", s/60}')
  if [ $rc = 0 ]; then res=ok; elif [ $rc = 124 ]; then res=TIMEOUT; else res=FAIL; fi
  read -r big peak < <(awk '{if ($2>m[$1]) m[$1]=$2} END {b="-"; v=0; for (x in m) if (m[x]>=v) {v=m[x]; b=x}; sub(/^OAI\/NumberTheory\/Transcendence\//, "", b); sub(/\.lean$/, "", b); printf "%s %.1f\n", b, v/1048576}' "$OUT/steps/$name.samples")
  err=$(grep -m1 -E 'error:|✖' "$OUT/steps/$name.out" | sed 's|.*error: ||' | cut -c1-100)
  [ $res = ok ] && err=""
  printf '%-52s %-8s %6s %8s  %s\n' "$name" "$res" "$mins" "$peak" "$big${err:+ / $err}" | tee -a "$SUM"
  return $rc
}

# ---------- step 0: preflight
echo "=== step 0: preflight"
cat > "$OUT/pre/Pre.lean" <<'LEAN'
import Mathlib
namespace Pre
noncomputable def G : ℝ := ∑' j : ℕ, (-1 : ℝ) ^ j / ((2 * j + 1 : ℕ) : ℝ) ^ 2
theorem G_summable : Summable (fun j : ℕ => (-1 : ℝ) ^ j / ((2 * j + 1 : ℕ) : ℝ) ^ 2) := by
  have hs : Summable (fun j : ℕ => 1 / ((j + 1 : ℕ) : ℝ) ^ 2) :=
    (summable_nat_add_iff 1).mpr (Real.summable_one_div_nat_pow.mpr (by norm_num : 1 < 2))
  apply Summable.of_norm_bounded hs
  intro j
  have h1 : ((j + 1 : ℕ) : ℝ) ^ 2 ≤ ((2 * j + 1 : ℕ) : ℝ) ^ 2 := by
    gcongr
    omega
  have h0 : (0 : ℝ) < ((j + 1 : ℕ) : ℝ) ^ 2 := by positivity
  calc ‖(-1 : ℝ) ^ j / ((2 * j + 1 : ℕ) : ℝ) ^ 2‖ = 1 / ((2 * j + 1 : ℕ) : ℝ) ^ 2 := by
        first
          | simp
          | rw [norm_div, norm_pow, norm_neg, norm_one, one_pow, norm_pow, Real.norm_natCast]
    _ ≤ 1 / ((j + 1 : ℕ) : ℝ) ^ 2 := one_div_le_one_div_of_le h0 h1
theorem G_hasSum : HasSum (fun j : ℕ => (-1 : ℝ) ^ j / ((2 * j + 1 : ℕ) : ℝ) ^ 2) G := by
  unfold G
  exact G_summable.hasSum
end Pre
#print axioms Pre.G_hasSum
LEAN
cat > "$OUT/pre/PreInst.lean" <<'LEAN'
import Mathlib
attribute [-instance] instCommCStarAlgebraComplex
noncomputable def algWithout : Algebra (algebraicClosure ℚ ℂ) ℂ := inferInstance
attribute [instance] instCommCStarAlgebraComplex
example : algWithout = (inferInstance : Algebra (algebraicClosure ℚ ℂ) ℂ) := rfl
LEAN
echo "pre" > "$OUT/current"
lake env lean -R "$OUT/pre" -o "$OUT/olean/Pre.olean" "$OUT/pre/Pre.lean" > "$OUT/pre/Pre.out" 2>&1; rc=$?
echo "preflight G_summable/G_hasSum: exit $rc; $(grep -m2 -E 'error|axioms' $OUT/pre/Pre.out | tr '\n' ' ' | cut -c1-160)" | tee -a "$FIN"
[ $rc = 0 ] || finish "preflight failed: G_summable/G_hasSum do not compile with this Mathlib (see $OUT/pre/Pre.out)"
lake env lean "$OUT/pre/PreInst.lean" > "$OUT/pre/PreInst.out" 2>&1; rc=$?
echo "preflight instance check (Mathlib level): exit $rc $(grep -m1 error $OUT/pre/PreInst.out | cut -c1-140)" | tee -a "$FIN"
LC="$(dirname "$(lake env which lean 2>/dev/null)")/leanchecker"
if [ -x "$LC" ]; then
  lake env bash -c "LEAN_PATH=\$LEAN_PATH:$OUT/olean $LC Pre" > "$OUT/pre/check.out" 2>&1; rc=$?
  echo "preflight leanchecker on Pre: exit $rc $(tail -n1 $OUT/pre/check.out | cut -c1-140)" | tee -a "$FIN"
  [ $rc = 0 ] || LC=""
else
  echo "preflight leanchecker: not found next to lean ($LC); the kernel recheck will be skipped" | tee -a "$FIN"; LC=""
fi

# ---------- step 1, 2, 3
if [ $START_STEP -le 1 ]; then
echo "=== step 1: raised-limit modules outside the downstream set, one at a time"
i=0; for m in $STEP1; do i=$((i+1)); step "1.$(printf %02d $i) ${m#$T.}" $STEP_MIN "$m" || finish "stopped in step 1 at ${m#$T.}"; done
echo "=== step 2: bulk build of the 11 imports that are not downstream"
step "2 bulk (11 imports)" $BULK_MIN $STEP2 || finish "stopped in step 2"
echo "=== step 3: the 22 downstream modules, one at a time"
i=0; for m in $STEP3; do i=$((i+1)); lim=$STEP_MIN; case " $HEAVY " in *" $m "*) lim=$HEAVY_MIN;; esac
  step "3.$(printf %02d $i) ${m#$T.}" $lim "$m" || finish "stopped in step 3 at ${m#$T.}"; done
else
  echo "=== steps 1-3 skipped (START_STEP=$START_STEP: built in an earlier run on this disk)" | tee -a "$FIN"
fi

# ---------- step 4
echo "=== step 4: CatalanExponent.lean"
step "4.0 MixedTate.Dirichlet.TrivialIndex (defines DLIndex.zeta)" $STEP_MIN $T.MixedTate.Dirichlet.TrivialIndex || finish "stopped at TrivialIndex"
echo "ours" > "$OUT/current"
lake env lean -R "$SRC" -o "$OUT/olean/CatalanExponent.olean" "$SRC/CatalanExponent.lean" > "$OUT/ours.out" 2>&1; rc=$?
{ echo "CatalanExponent.lean (md5 $(md5sum $SRC/CatalanExponent.lean | cut -c1-8)): exit $rc"
  grep -vE 'has local changes' "$OUT/ours.out" | head -80; } >> "$FIN"
if [ $rc = 0 ] && [ -n "$LC" ]; then
  for mod in CatalanExponent $T.Deep.Absolute.PPOmegaAction $T.Deep.Absolute.PPProjective; do
    lake env bash -c "LEAN_PATH=\$LEAN_PATH:$OUT/olean $LC $mod" > "$OUT/check_${mod##*.}.out" 2>&1; rc2=$?
    echo "leanchecker ${mod#$T.}: exit $rc2 $(tail -n1 $OUT/check_${mod##*.}.out | cut -c1-140)" >> "$FIN"
  done
  timeout "${FRESH_MIN}m" lake env bash -c "LEAN_PATH=\$LEAN_PATH:$OUT/olean $LC --fresh CatalanExponent" > "$OUT/check_fresh.out" 2>&1; rc3=$?
  echo "leanchecker --fresh CatalanExponent: exit $rc3 (124 = limit ${FRESH_MIN} min) $(tail -n1 $OUT/check_fresh.out | cut -c1-140)" >> "$FIN"
fi
finish "all steps done"
}
