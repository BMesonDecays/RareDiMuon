while read ds; do
    printf "%-120s " "$ds"
    dasgoclient -query="summary dataset=$ds" \
    | jq -r '.[0] | "\(.nevents)\t\(.nfiles)\t\(.size)"'
done < datasets.txt
