#!/bin/bash

for f in *.tnt; do
    base="${f%.tnt}"
    runfile="${base}.run"

    cat > "$runfile" <<EOF
log ${base}.log;

mxram 100000;
rseed *;

proc $f;

taxname =;

hold 100000;

xmult: replic 1000 ratchet 5 nodrift fuse 5 hits 10;
xmult;

tsave *${base}_mpts.tnttre;
save;
tsave/;

nelsen *;
tchoose /;
tplot;

run STATS.RUN;

ttags =;
blength *0;

tsave *${base}_consensus_bootstraps.tnttre;

resample boot replic 100 [xmult = replic 5 ratchet 3];

save*;
tsave/;

ttags -;
log/;
proc/;
quit;
EOF

    echo "Created $runfile"
done
