#!/bin/bash

INSTANCES=(
    "compacte/instanceChunk_1_O20_R20_C95_opt_1.txt"
    "compacte/instanceChunk_1_O40_R40_C205_opt_1.txt"
    "compacte/instanceChunk_1_O40_R100_C95_opt_5.txt"
    "Contained/instanceContained_1_O20_R40_C75_opt_2.txt"
    "Contained/instanceContained_1_O80_R80_C300_opt_1.txt"
    "Contained/instanceContained_2_O40_R40_C150_opt_1.txt"
    "skwed/instanceSkewed_1_O40_R80_C120_opt_2.txt"
    "skwed/instanceSkewed_1_O40_R100_C60_opt_5.txt"
    "skwed/instanceSkewed_1_O40_R200_C120_opt_5.txt"
)

TMPFILE="/tmp/v5_run.jl"
LOGDIR="logs"
mkdir -p "$LOGDIR"

echo "========================================"
echo "  BENCHMARK — ${#INSTANCES[@]} instances"
echo "========================================"

for i in "${!INSTANCES[@]}"; do
    INST="${INSTANCES[$i]}"
    NAME=$(basename "$INST")
    NUM=$((i+1))
    LOGFILE="$LOGDIR/result_${NUM}_${NAME%.txt}.txt"

    echo ""
    echo "[$NUM/${#INSTANCES[@]}] $NAME"
    echo "----------------------------------------"

    sed "s|load_instance(\".*\")|load_instance(\"$INST\")|" v5.jl > "$TMPFILE"
    julia "$TMPFILE" 2>&1 | tee "$LOGFILE"

    echo "→ Log sauvegardé : $LOGFILE"
done

echo ""
echo "========================================"
echo "  RÉCAPITULATIF"
echo "========================================"
printf "%-45s | %-8s | %-8s | %-8s | %-6s\n" "Instance" "MAD_ref" "MAD_opt" "Amél." "Statut"
echo "$(printf '%.0s-' {1..90})"

for i in "${!INSTANCES[@]}"; do
    INST="${INSTANCES[$i]}"
    NAME=$(basename "$INST")
    NUM=$((i+1))
    LOGFILE="$LOGDIR/result_${NUM}_${NAME%.txt}.txt"

    if [ -f "$LOGFILE" ]; then
        MAD_REF=$(grep "MAD naïf"     "$LOGFILE" | tail -1 | grep -oP '[0-9]+\.[0-9]+' | head -1)
        MAD_OPT=$(grep "MAD Optimisé" "$LOGFILE" | tail -1 | grep -oP '[0-9]+\.[0-9]+' | head -1)
        AMELIO=$(grep "Amélioration"  "$LOGFILE" | tail -1 | grep -oP '[0-9]+\.[0-9]+' | head -1)
        STATUT=$(grep -oP "SOLUTION (OPTIMALE|TROUVÉE \(LIMITE)" "$LOGFILE" | head -1)

        [ -z "$MAD_REF" ] && MAD_REF="N/A"
        [ -z "$MAD_OPT" ] && MAD_OPT="N/A"
        [ -z "$AMELIO"  ] && AMELIO="parfait"
        [ -z "$STATUT"  ] && STATUT="ECHEC"

        printf "%-45s | %-8s | %-8s | %-8s | %s\n" \
            "${NAME:0:45}" "$MAD_REF" "$MAD_OPT" "$AMELIO" "$STATUT"
    fi
done

echo "$(printf '%.0s=' {1..90})"
