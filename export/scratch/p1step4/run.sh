#!/bin/bash
# usage: run.sh tag key=value ...   (writes <tag>.dat and <tag>.log in the current folder)
tag=$1; shift
cp $(dirname $0)/base.dat $tag.dat
for kv in "$@"; do k=${kv%%=*}; v=${kv#*=}
  if grep -q "^$k:" $tag.dat; then sed -i "s|^$k:.*|$k: $v|" $tag.dat; else echo "$k: $v" >> $tag.dat; fi; done
sed -i "s|^outfile:.*|outfile: $tag.out|" $tag.dat
/home/user/build_p1/parMooN_nse2d_SEQUENTIAL $tag.dat > $tag.log 2>&1; echo "$tag rc=$?"
