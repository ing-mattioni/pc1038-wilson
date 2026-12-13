#!/bin/sh
set -eu
cd "$(dirname "$0")"
echo 'No checking program for this problem. Author diagnostics only.'
for dir in submission submission/I submission/II; do
    echo "$dir"
    sh "$dir/reproduce.sh"
done
