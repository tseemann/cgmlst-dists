#!/usr/bin/env bats

setup() {
  name="cgmlst-dists"
  bats_require_minimum_version 1.5.0
  dir=$(dirname "$BATS_TEST_FILENAME")
  cd "$dir"
  bin="$dir/../$name"
  exe="$bin -q"
}

@test "Binary exists" {
  [[ -x "$bin" ]]
}

@test "Version (-v)" {
  run -0 "$bin" -v
  [[ "${lines[0]}" =~ ^"$name"[[:space:]][0-9]+\.[0-9]+\.[0-9]+$ ]]
}

@test "Help (-h)" {
  run -0 "$bin" -h
  [[ "$output" =~ "USAGE" ]]
  [[ "$output" =~ "-p" ]]
}

@test "No parameters fails" {
  run ! "$bin"
}

@test "Bad option fails" {
  run ! "$bin" -Y
}

@test "Nonexistent file fails" {
  run ! "$bin" does_not_exist.tab
  [[ "$output" =~ "ERROR" ]]
}

@test "Empty input (/dev/null)" {
  run -0 "$bin" -q /dev/null
}

@test "Default TSV output (boring.tab)" {
  run -0 $exe boring.tab
  expected=$(printf "cgmlst-dists\tS1\tS2\tS3\tS4\tS5\nS1\t0\t3\t2\t3\t1\nS2\t3\t0\t4\t3\t3\nS3\t2\t4\t0\t2\t1\nS4\t3\t3\t2\t0\t2\nS5\t1\t3\t1\t2\t0")
  [[ "$output" == "$expected" ]]
}

@test "Default TSV output (chewie.tab)" {
  run -0 $exe chewie.tab
  [[ "${#lines[@]}" -eq 11 ]]
  [[ "${lines[0]}" == $'cgmlst-dists\tSQ93127\tSQ31348\tSQ22081\tSQ82664\tSQ92414\tSQ92811\tSQ92433\tSQ61176\tSQ81517\tSQ81726' ]]
  [[ "${lines[1]}" == $'SQ93127\t0\t0\t3\t4\t4\t0\t4\t3\t4\t0' ]]
  [[ "${lines[10]}" == $'SQ81726\t0\t0\t4\t5\t5\t0\t5\t4\t5\t0' ]]
}

@test "CSV output (-c)" {
  run -0 $exe -c boring.tab
  expected=$(printf "cgmlst-dists,S1,S2,S3,S4,S5\nS1,0,3,2,3,1\nS2,3,0,4,3,3\nS3,2,4,0,2,1\nS4,3,3,2,0,2\nS5,1,3,1,2,0")
  [[ "$output" == "$expected" ]]
}

@test "Lower triangle mode (-m 1)" {
  run -0 $exe -m 1 boring.tab
  expected=$(printf "cgmlst-dists\tS1\tS2\tS3\tS4\tS5\nS1\t0\nS2\t3\t0\nS3\t2\t4\t0\nS4\t3\t3\t2\t0\nS5\t1\t3\t1\t2\t0")
  [[ "$output" == "$expected" ]]
}

@test "Upper triangle mode (-m 2)" {
  run -0 $exe -m 2 boring.tab
  expected=$(printf "cgmlst-dists\tS1\tS2\tS3\tS4\tS5\nS1\t0\t3\t2\t3\t1\nS2\t0\t4\t3\t3\nS3\t0\t2\t1\nS4\t0\t2\nS5\t0")
  [[ "$output" == "$expected" ]]
}

@test "Full matrix mode (-m 3) matches default" {
  diff -u <($exe boring.tab) <($exe -m 3 boring.tab)
}

@test "PHYLIP full matrix (-p)" {
  run -0 $exe -p boring.tab
  expected=$(printf "    5\nS1         0 3 2 3 1\nS2         3 0 4 3 3\nS3         2 4 0 2 1\nS4         3 3 2 0 2\nS5         1 3 1 2 0")
  [[ "$output" == "$expected" ]]
}

@test "PHYLIP lower triangle (-p -m 1)" {
  run -0 $exe -p -m 1 boring.tab
  expected=$(printf "    5\nS1\nS2         3\nS3         2 4\nS4         3 3 2\nS5         1 3 1 2")
  [[ "$output" == "$expected" ]]
}

@test "PHYLIP upper triangle (-p -m 2)" {
  run -0 $exe -p -m 2 boring.tab
  expected=$(printf "    5\nS1         3 2 3 1\nS2         4 3 3\nS3         2 1\nS4         2\nS5")
  [[ "$output" == "$expected" ]]
}

@test "Short-circuit max distance (-x)" {
  run -0 $exe -x 2 boring.tab
  expected=$(printf "cgmlst-dists\tS1\tS2\tS3\tS4\tS5\nS1\t0\t2\t2\t2\t1\nS2\t2\t0\t2\t2\t2\nS3\t2\t2\t0\t2\t1\nS4\t2\t2\t2\t0\t2\nS5\t1\t2\t1\t2\t0")
  [[ "$output" == "$expected" ]]
}

@test "Special chewBBACA allele codes (INF, PLOT3, PLOT5, LNF, NIPH, ASM)" {
  cat > "$BATS_TEST_TMPDIR/codes.tab" <<'EOF'
FILE	G1	G2	G3	G4	G5	G6
A	1	INF-2	3	PLOT3	PLOT5	10
B	1	2	INF-3	4	5	10
C	LNF	NIPH	ASM	4	5	11
EOF
  run -0 $exe "$BATS_TEST_TMPDIR/codes.tab"
  # A vs B: G1=1/1, G2=2/2, G3=3/3, G4=0/4, G5=0/5, G6=10/10 => 0
  # A vs C: G6=10/11 => 1
  # B vs C: G4=4/4, G5=5/5, G6=10/11 => 1
  expected=$(printf "cgmlst-dists\tA\tB\tC\nA\t0\t0\t1\nB\t0\t0\t1\nC\t1\t1\t0")
  [[ "$output" == "$expected" ]]
}

@test "Blank and whitespace-only lines are ignored" {
  {
    printf "\n   \n"
    head -n 3 boring.tab
    printf "\n\t \n"
    tail -n +4 boring.tab
    printf "\n\n"
  } > "$BATS_TEST_TMPDIR/blanks.tab"
  diff -u <($exe boring.tab) <($exe "$BATS_TEST_TMPDIR/blanks.tab")
}

@test "CRLF line endings are handled" {
  sed 's/$/\r/' boring.tab > "$BATS_TEST_TMPDIR/crlf.tab"
  diff -u <($exe boring.tab) <($exe "$BATS_TEST_TMPDIR/crlf.tab")
}

@test "Row with too few columns fails" {
  cat > "$BATS_TEST_TMPDIR/short.tab" <<'EOF'
FILE	G1	G2	G3
S1	1	2	3
S2	1	2
EOF
  run ! "$bin" "$BATS_TEST_TMPDIR/short.tab"
  [[ "$output" =~ "ERROR" ]]
}

@test "Row with too many columns fails" {
  cat > "$BATS_TEST_TMPDIR/long.tab" <<'EOF'
FILE	G1	G2
S1	1	2
S2	1	2	3
EOF
  run ! "$bin" "$BATS_TEST_TMPDIR/long.tab"
  [[ "$output" =~ "ERROR" ]]
}

@test "Very wide table (>100 KB line length)" {
  awk 'BEGIN {
    n = 20000
    printf "FILE"; for (i=1; i<=n; i++) printf "\tLOCUS_%05d", i; printf "\n"
    printf "S1";   for (i=1; i<=n; i++) printf "\t1";            printf "\n"
    printf "S2";   for (i=1; i<=n; i++) printf "\t%d", (i>n-5 ? 2 : 1); printf "\n"
  }' > "$BATS_TEST_TMPDIR/wide.tab"
  run -0 $exe "$BATS_TEST_TMPDIR/wide.tab"
  expected=$(printf "cgmlst-dists\tS1\tS2\nS1\t0\t5\nS2\t5\t0")
  [[ "$output" == "$expected" ]]
}

@test "Quiet mode suppresses stderr" {
  stderr=$("$bin" -q boring.tab 2>&1 >/dev/null)
  [[ -z "$stderr" ]]
}

@test "Non-quiet mode prints 100.00% progress to stderr" {
  stderr=$("$bin" -m 1 boring.tab 2>&1 >/dev/null)
  [[ "$stderr" =~ "100.00%" ]]
}

@test "Multi-threading (-j 1 vs -j 4) produces identical output (100.tab)" {
  diff -u <($exe -j 1 100.tab) <($exe -j 4 100.tab)
}

@test "Large table lower-triangle (-m 1 on 100.tab)" {
  run -0 $exe -m 1 100.tab
  [[ "${#lines[@]}" -eq 101 ]]
}

@test "Hashed profiles (-H) with SHA-1 hashes and missing codes" {
  cat > "$BATS_TEST_TMPDIR/hashed.tab" <<'EOF'
FILE	L1	L2	L3	L4	L5	L6
S1	a94a8fe5ccb19ba61c4c0873d391e987982fbbd3	00000000000000000000000000000001	deadbeef	ASM	ALM	EXC
S2	A94A8FE5CCB19BA61C4C0873D391E987982FBBD3	00000000000000000000000000000002	INF-deadbeef	-	NA	0
S3	a94a8fe5ccb19ba61c4c0873d391e987982fbbd3	00000000000000000000000000000001	cafebabe	LNF	NIPH	PLOT3
EOF
  run -0 $exe -H "$BATS_TEST_TMPDIR/hashed.tab"
  # S1 vs S2: L1 same (case-insensitive), L2 diff (tail bit), L3 same (INF- prefix), L4-L6 ignored => 1
  # S1 vs S3: L1 same, L2 same, L3 diff, L4-L6 ignored => 1
  # S2 vs S3: L1 same, L2 diff, L3 diff, L4-L6 ignored => 2
  expected=$(printf "cgmlst-dists\tS1\tS2\tS3\nS1\t0\t1\t1\nS2\t1\t0\t2\nS3\t1\t2\t0")
  [[ "$output" == "$expected" ]]
}

@test "Hashed profiles (-H) combined with -p and -x" {
  cat > "$BATS_TEST_TMPDIR/hashed2.tab" <<'EOF'
FILE	L1	L2	L3
S1	1111aaaa	2222bbbb	3333cccc
S2	1111bbbb	2222cccc	3333dddd
EOF
  run -0 $exe -H -p -x 2 "$BATS_TEST_TMPDIR/hashed2.tab"
  expected=$(printf "    2\nS1         0 2\nS2         2 0")
  [[ "$output" == "$expected" ]]
}
