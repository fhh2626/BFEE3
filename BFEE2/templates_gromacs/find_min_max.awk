# With -v update=1 the arguments are PMFs in stage order, then the Colvars file.
# A single PMF without this option still prints its minimum position.
BEGIN {
    split("eulerTheta eulerPhi eulerPsi polarTheta polarPhi", angles, " ")
    count = update ? ARGC - 2 : 1
    number = "^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([Ee][+-]?[0-9]+)?$"
}

update && FILENAME == ARGV[ARGC - 1] {
    if ($1 == "colvars") cv = $2
    if ($1 == "centers" && cv in position) {
        sub(/centers[ \t]+[^ \t]+/, "centers " sprintf("%.7f", position[cv]))
        seen[cv]++
    }
    if ($1 == "}") cv = ""
    print
    next
}

FNR == 1 { stage++ }
$1 == "#" && NF == 5 && $4 ~ /^[0-9]+$/ { expected[stage] = $4 }
NF && $1 !~ /^#/ {
    if (NF != 2 || $1 !~ number || $2 !~ number) {
        print "Invalid PMF data in " FILENAME > "/dev/stderr"
        exit 1
    }
    if (!rows[stage]++ || $2 + 0 < minimum[stage]) {
        minimum[stage] = $2 + 0
        position[angles[stage]] = $1 + 0
    }
}

END {
    for (i = 1; i <= count; i++) {
        if (!rows[i] || (i in expected && rows[i] != expected[i])) {
            print "Missing or incomplete PMF: " ARGV[i] > "/dev/stderr"
            exit 1
        }
        if (update && seen[angles[i]] != 1) {
            print "Expected one restraint center for " angles[i] > "/dev/stderr"
            exit 1
        }
    }
    if (!update) printf("%.7f\n", position[angles[1]])
}
