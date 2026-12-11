#!/bin/sh
# End-to-end, checkable mobile-probe comparison chain.
#
# Usage: tools/mobile_flow.sh <thermal-handoff binary> <repository root> <work dir>
#
# Exercises the synthetic box-change case (fixtures/mobile):
#   * original MOBILE 1 material with two team move registrations straddling
#     the t=20 s handoff boundary -> proven-old readings decided, transition
#     readings suspended with explicit reasons;
#   * LOCATIONS 1 supplement -> every reading decided and all located
#     residuals against the independent reference stay within 0.1 K;
#   * byte-exact re-verification of the old verdict after localization;
#   * issuance and re-verification of the independent fixed-probe certificate
#     using the legacy SURVEY 1 format;
#   * the measurement-deviation exit path (exit code 3).
set -eu

app=$1
root=$2
work=$3
mkdir -p "$work"
scene="$root/fixtures/mobile/boxchange.therm"
record="$root/fixtures/mobile/boxchange.mobile"
locations="$root/fixtures/mobile/boxchange.locations"
survey="$root/fixtures/mobile/boxchange-ref.survey"

"$app" pause "$scene" 3 "$work/mobile.ckpt" > "$work/pause.out"

# --- Original material: ambiguity retained, proven parts issued -----------
"$app" mobile "$scene" "$work/mobile.ckpt" "$record" "$work/old.verdict" \
    > "$work/old.out"
grep -q '^summary 11 7 0 4 held$' "$work/old.out"
grep -q '^row rec1 s01 .* confirmed record:side$' "$work/old.out"
grep -q '^row rec1 s11 .* confirmed team-envelope:after$' "$work/old.out"
grep -q '^row rec1 s07 .* uncertain record:among$' "$work/old.out"
grep -q 'MOVE_TIME_DISPUTE' "$work/old.out"
grep -q 'stage-boundary=20 stage-name=handoff' "$work/old.out"
# The published artifact carries the same summary and hold reasons.
grep -q '^summary 11 7 0 4 held$' "$work/old.verdict"
grep -q 'MOVE_TIME_DISPUTE' "$work/old.verdict"

# --- Localization supplement: all readings decided, <= 0.1 K -------------
"$app" mobile "$scene" "$work/mobile.ckpt" "$record" "$locations" \
    "$work/located.verdict" > "$work/located.out"
grep -q '^summary 11 11 0 0 complete$' "$work/located.out"
grep -q '^row rec1 s07 .* confirmed location:fix$' "$work/located.out"
grep -q '^track rec1 old buffer ' "$work/located.out"
grep -q '^track rec1 core core ' "$work/located.out"
# Every located check line: column 8 is |predicted - independent reference|.
if awk 'BEGIN{bad=0} $1=="check" && $8>0.1 {bad=1; print "residual too large:", $0} END{exit bad}' \
    "$work/located.out"; then
    :
else
    echo "mobile_flow: located residual exceeds 0.1 K" >&2
    exit 1
fi

# --- Old materials still re-verify after localization arrives -------------
"$app" recheck "$scene" "$work/mobile.ckpt" "$record" "$work/old.verdict" \
    > "$work/recheck-old.out"
grep -q 'mobile verdict verified' "$work/recheck-old.out"
"$app" recheck "$scene" "$work/mobile.ckpt" "$record" "$locations" \
    "$work/located.verdict" > "$work/recheck-located.out"
grep -q 'mobile verdict verified' "$work/recheck-located.out"
# Re-run the old-only re-verification explicitly: the earlier hold result and
# its suspension reasons must remain reproducible from the old record.
"$app" recheck "$scene" "$work/mobile.ckpt" "$record" "$work/old.verdict" \
    > "$work/recheck-old-again.out"
grep -q 'mobile verdict verified' "$work/recheck-old-again.out"

# --- Independent fixed probes: certificate issuable before localization ----
"$app" certify "$scene" "$work/mobile.ckpt" "$survey" "$work/fixed.cert" \
    > "$work/cert.out"
grep -q '^residuals 6 0 ' "$work/cert.out"
grep -q '^certificate .* disposition=confirmed$' "$work/cert.out"
"$app" verify-cert "$scene" "$survey" "$work/fixed.cert" \
    > "$work/cert-verify.out"
grep -q 'certificate verified' "$work/cert-verify.out"

# The legacy SURVEY 1 comparison path keeps working unchanged.
"$app" compare "$scene" "$work/mobile.ckpt" "$survey" > "$work/ref-compare.out"
grep -q '^residuals 6 0 ' "$work/ref-compare.out"

# --- Measurement deviation class and exit code 3 -------------------------
cat > "$work/bias.mobile" <<'EOF'
MOBILE 1
# One located reading with a deliberate recorder bias.
sample rec1 bias1 2 9.0 0.1 at 2 12
EOF
set +e
"$app" mobile "$scene" "$work/mobile.ckpt" "$work/bias.mobile" \
    "$work/bias.verdict" > "$work/bias.out"
bias_rc=$?
set -e
test "$bias_rc" -eq 3
grep -q '^summary 1 0 1 0 deviation$' "$work/bias.out"
grep -q 'MEASUREMENT_DEVIATION' "$work/bias.out"

echo "mobile_flow OK: old-held -> located-complete -> recheck -> fixed certificate -> deviation"
