#!/bin/sh
# Software verification of the limited searches at p=17.
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
: "${CXX:=c++}"
for f in reflection orbits involutions swap verify
do
 "$CXX" -std=c++17 -O3 "$f.cpp" -o "$tmp/$f"
done
for p in 5 7 11 13 17; do "$tmp/orbits" "$p"; done > "$tmp/orbits.out"
cmp "$tmp/orbits.out" orbits.txt
"$tmp/reflection" > "$tmp/reflection.out"
cmp "$tmp/reflection.out" reflection.txt
"$tmp/involutions" > "$tmp/list"
awk 'NF!=19||$1<1||$1>8||$2<=0{bad=1}
{
    weight+=$2
    f=17-2*$1
    pairs=1
    for(i=f;i>0;i-=2)pairs*=i
    choose=1
    for(i=1;i<=8;i++)choose=choose*(f+1-i)/i
    lists+=1+80640*(pairs+choose)
}
END{if(NR!=46057||weight!=12487503||lists!=177451430377||bad)exit 1
    printf "%d involution representatives, %.0f permutations, %.0f diagonal lists.\n",NR,weight,lists}' "$tmp/list"
"$tmp/verify" < "$tmp/list"
echo "Orbit counts, reflection and determinant checks passed."
if [ "${1:-}" = quick ]; then exit 0; fi
# Use four independent processes. Each receives disjoint representatives.
jobs=""
for j in 0 1 2 3
do
 awk -v j="$j" '(NR-1)%4==j' "$tmp/list" > "$tmp/part$j"
 "$tmp/swap" < "$tmp/part$j" > "$tmp/hits$j" 2> "$tmp/log$j" &
 jobs="$jobs $!"
done
for pid in $jobs; do wait "$pid"; done
awk 'NF!=12{exit 1} {for(j=1;j<=12;j++)t[j]+=$j}
END{for(j=1;j<=12;j++)printf "%.0f%s",t[j],(j==12?"\n":" ")}' "$tmp"/log? > "$tmp/summary"
echo '46057 4123174 75029788 122391544 23 17 19 17 17 17 17 17' > "$tmp/expected"
cmp "$tmp/summary" "$tmp/expected"
awk '$1!="HIT" || NF!=38 || $21!="b"{bad=1}
{a[$32]++}
END{if(NR!=17||bad)exit 1;for(i=0;i<17;i++)if(a[i]!=1)exit 1}' "$tmp"/hits?
echo "All 17 interchange survivors verified as Clifford."
echo "This is a symmetry test. The complete census at 17 remains open."
