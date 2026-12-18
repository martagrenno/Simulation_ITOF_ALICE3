#!/bin/bash

set -e

cd ~/alice/sim_hi_new

# Campo magnetico ALICE 3
export ALICE3_SIM_FIELD=ON
export ALICE3_MAGFIELD_MACRO="$HOME/alice/O2/Detectors/Upgrades/ALICE3/macros/ALICE3Field.C"

for mask in standard 0
do
    folder="Results_1kHz_mask_${mask}"

    mkdir "$folder"
    cd "$folder"

    # Collegamento ai file della simulazione
    ln -s ../o2sim*.root .

    # Digitizzazione
    if [ "$mask" = "standard" ]; then

        o2-sim-digitizer-workflow \
            --interactionRate 1000 \
            --severity debug \
            --run 300000 > digilog.txt 2>&1

    else

        o2-sim-digitizer-workflow \
            --interactionRate 1000 \
            --severity debug \
            --configKeyValues "TF3DigitizerParam.maskWindow=0" \
            --run 300000 > digilog.txt 2>&1

    fi

    # Clusterizzazione
    o2-alice3-iotof-reco-workflow > output_cls.txt 2>&1

    cd ..
done