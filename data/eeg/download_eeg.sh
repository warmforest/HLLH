#!/usr/bin/env bash
# Download the seven chb01 recordings with an annotated seizure from the CHB-MIT Scalp EEG
# Database (PhysioNet, https://physionet.org/content/chbmit/1.0.0/) into this folder (about 270 MB).
set -e
cd "$(dirname "$0")"
for f in chb01_03 chb01_04 chb01_15 chb01_16 chb01_18 chb01_21 chb01_26; do
  [ -f "$f.edf" ] || wget -q --show-progress "https://physionet.org/files/chbmit/1.0.0/chb01/$f.edf"
done
ls -l *.edf
