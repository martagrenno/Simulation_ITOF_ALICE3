#!/bin/bash

set -e

cd "$(dirname "$0")"
base="$PWD"

export ALICE3_SIM_FIELD=ON
export ALICE3_MAGFIELD_MACRO="$HOME/alice/O2/Detectors/Upgrades/ALICE3/macros/ALICE3Field.C"

# Simulazione Monte Carlo (gia' effettuata)
# o2-sim-serial-run5 \
#     --detectorList="ALICE3" \
#     --readoutDetectors TF3 \
#     -g pythia8pp \
#     --run 300000 \
#     -n 40000 > simlog.txt 2>&1

# Cartelle e configurazioni della digitizzazione
folders=(
    Results_mask_standard
    Results_mask_0
    Results_HitInActiveRegion
)

configs=(
    ""
    "TF3DigitizerParam.maskWindow=0"
    "TF3DigitizerParam.nSimSteps=1;TF3DigitizerParam.maskWindow=0;TF3DigitizerParam.tdcBusyTime=0;TF3DigitizerParam.chargeThreshold=0"
)

# Loop sulle digitizzazioni
for i in "${!folders[@]}"; do

    folder="${folders[$i]}"
    config="${configs[$i]}"

    [[ -e "$folder" ]] && continue
    mkdir "$folder"

    # Collego i file MC grandi e copio gli altri
    for file in o2sim.root o2sim_*.root; do
        [[ -f "$file" ]] || continue
        case "$file" in
            o2sim.root|o2sim_Kine.root|o2sim_Hits*.root)
                ln -s "$base/$file" "$folder/"
                ;;
            *)
                cp "$file" "$folder/"
                ;;
        esac
    done

    echo "Digitizzazione: $folder"

    cd "$folder"

    options=()
    if [[ -n "$config" ]]; then
        options=(--configKeyValues "$config")
    fi

    o2-sim-digitizer-workflow \
        --interactionRate 24000000 \
        --severity debug \
        "${options[@]}" \
        --run 300000 > digilog.txt 2>&1

    cd "$base"

done
