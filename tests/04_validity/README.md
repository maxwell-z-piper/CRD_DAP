
# Script 4 Validity tests

These scripts test the validity of Script 4 and how our global disk modeling affects the actual results that we produce. See [Paper_Plan_and_Stage_4_Tests.md](/docs/Paper_Plan_and_Stage_4_Tests.md) for more information and design philosophy. 

The following are commands to run each of the three tests:

## Test 1

## Test 2

## Test 3

This asks: Can the spatial velocity model introduce an apparent difference in stellar age or metallicity between two disks with identical populations? Can the decomposition recover the size and direction of an injected difference? This test compares each disk with its known input and carry the measured kinematics through to the aperture population statistics.

### Calling Sequence:
It's a good idea to run just the first experiment to test for errors:
```bash
conda activate crd_dap
cd /Users/maxpiper/CRD_DAP

python tests/04_validity/Validate_Script4_Recovery.py \
    --experiment 1 \
    --workers 14
```

Once happy, you can run all 6 experiments:
```bash
python tests/04_validity/Validate_Script4_Recovery.py \
    --experiment all \
    --workers 14 \
    --resume
```

Products will appear in `.../CRD_DAP/tests/04_validity/phase1/`.

