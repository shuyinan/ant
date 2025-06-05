#!/bin/bash
rm -f comp
for file in $(ls *.in | sed -e 's/\.[a-zA-Z]*$//')
do
diff ./output/$file.out ./output2024/$file.out >> comp
done
