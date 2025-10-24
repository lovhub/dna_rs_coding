#!/bin/bash

while read name
do
	arr=(`grep "total_reads" ./seq/${name}.json | head -n2 | cut -d":" -f2 | sed 's/,$//' | paste -s`)
	fil=`grep "filter_" ./seq/${name}.json | awk '{print $2}' | sed 's/,$//'`
	q30=`grep "q30_rate" ./seq/${name}.json | head -n1 | cut -d":" -f2 | sed 's/,$//'`
	pk=`grep "peak" ./seq/${name}.json | awk '{print $2}' | sed 's/,$//'`
	ok=`cat ./seq/${name}.seq | wc -l`
	LC_ALL=C grep -F -w -f vcf.chr1-22.seq ./seq/${name}.seq | sort | uniq -c | awk '{print $2"\t"$1}' > seq.ct
	sel=`awk '{sum+=$2}END{print sum}' seq.ct`
	cut -f1 seq.ct | LC_ALL=C grep -F -v -w -f - vcf.chr1-22.seq | awk '{print $1"\t0"}' | cat - seq.ct | sort -V > ./heatmap/${name}.ct
	cov=`awk '{if($2>0) a+=1;b+=1}END{print a/b}' ./heatmap/${name}.ct`
	a10=`cat ./heatmap/${name}.ct | wc -l | awk '{printf("%d\n",$1/10)}'`
	a90=`cat ./heatmap/${name}.ct | wc -l | awk '{printf("%d\n",9*$1/10)}'`
	x10=`sort -k2,2n ./heatmap/${name}.ct | head -n $a10 | tail -n1 | cut -f2`
	x90=`sort -k2,2n ./heatmap/${name}.ct | head -n $a90 | tail -n1 | cut -f2`

	f90=`echo -e $x10"\t"$x90 | awk '{print $2/($1+0.01)}'`
	ftR=`echo -e $fil"\t"${arr[0]} | awk '{print $1/$2}'`
	seR=`echo -e $ok"\t"${arr[1]} | awk '{print $1/$2}'`
	okR=`echo -e $ok"\t"$sel | awk '{print $2/$1}'`

	st=(`awk '{print length($1)}' vcf.chr1-22.seq | uniq -c | awk '{print $1"\t"$2}'`)

	echo -e "Sample\t"$name > ./${name}.qc
	echo -e "RawReads\t"${arr[0]} >> ./${name}.qc
	echo -e "Q30_rate\t"$q30 >> ./${name}.qc
	echo -e "InsertPeak\t"$pk >> ./${name}.qc
	echo -e "FilterRate\t"$ftR >> ./${name}.qc
	echo -e "ProperRate\t"$seR >> ./${name}.qc
	echo -e "CorrectRate\t"$okR >> ./${name}.qc
	echo -e "TarSeqCount\t"${st[0]} >> ./${name}.qc
	echo -e "TarSeqLength\t"${st[1]} >> ./${name}.qc
	echo -e "TarCoverage\t"$cov >> ./${name}.qc
	echo -e "Fold90/10\t"$f90 >> ./${name}.qc

	mv -f ./${name}.qc ./qc/
	rm -f seq.ct
done < samplelist
