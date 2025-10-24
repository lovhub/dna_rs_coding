#!/bin/bash

blast=/usr/softwares/ncbi-blast-2.12.0+/bin
qinw=/home/qingw/CORE/bin
bedtools=/usr/softwares/bin/bedtools_2.30.0
seqkit=/usr/softwares/bin/seqkit

ref=$PWD/vcf.chr1-22.seq

sample=$1

mkdir -p $PWD/ref $PWD/results/$sample
path=$PWD/results/$sample

awk '{print ">ref_"NR"\n"$1}' $ref > $PWD/ref/ref.fa
$blast/makeblastdb -dbtype nucl -in $PWD/ref/ref.fa

LC_ALL=C grep -F -w -f $ref $PWD/seq/${sample}.seq | sort | uniq -c | awk '{print $2"\t"$1}' > $path/${sample}.2
LC_ALL=C grep -F -v -w -f $ref $PWD/seq/${sample}.seq | awk '{print ">seq_"NR"\n"$1}' > $path/${sample}.fa
$blast/blastn -query $path/${sample}.fa -strand plus -db $PWD/ref/ref.fa -out $path/${sample}.bn -evalue 1e-20 -word_size 10 -outfmt "6 qaccver saccver slen evalue length mismatch gaps qstart qend sstart send qseq sseq" -dust no -perc_identity 80 -dbsize 4000000000 -num_threads 6
sort -k1,1V -k4,4g -k5,5rn $path/${sample}.bn | $qinw/group -c -g 0 -a 1- | cut -f1-13 > $path/${sample}.bn.2
mv -f $path/${sample}.bn.2 $path/${sample}.bn
awk '{print $1"\t0\t"$5"\t"$12"\t"$13}' $path/${sample}.bn > $path/${sample}.5
cut -f1-3 $path/${sample}.5 | $bedtools makewindows -b - -s 1 -w 1 -i winnum | cut -f4 > temp.nm
cut -f4 $path/${sample}.5 | sed 's/./&,/g' | sed 's/,$//' | $qinw/ungroup -k 0 -d ',' | paste temp.nm - > temp.qry
cut -f5 $path/${sample}.5 | sed 's/./&,/g' | sed 's/,$//' > temp.sub
cut -f5 $path/${sample}.5 | sort | uniq -c | awk '{print $2"\t"$1}' > $path/${sample}.20
cut -f1,3 $path/${sample}.5 | paste - temp.sub | $qinw/ungroup -k 2 -d ',' | paste - temp.qry | LC_ALL=C grep -F -v -w "N" | awk '{if($3!=$5) print $0}' > temp.ok
awk '{if($3=="-") printf("%s\t%d:I:ins%s:%.2f\n",$1,$4,$5,1000/$2);else if($5=="-") printf("%s\t%d:D:del%s:%.2f\n",$1,$4,$3,1000/$2);else printf("%s\t%d:M:%s->%s:%.2f\n",$1,$4,$3,$5,1000/$2)}' temp.ok | sort -k1,1V | $qinw/group -c -g 0 -a 1 -d '/' | sed 's/\/$//' > $path/${sample}.mut
rm -f temp.*
pm=`awk '{sum+=$2}END{print sum}' $path/${sample}.2`
all=`cat $path/${sample}.mut | wc -l | awk -v na=$pm '{print na+$1}'`
cut -f2 $path/${sample}.mut | sed 's/\//\n/g;s/:/\t/g' | cut -f3-4 | sort -k1,1V | $qinw/group -c -g 0 -a 1 | awk -v na=$all '{sum=0;for(i=2;i<=NF;i++) sum+=$i;printf("%s\t%.4f\n",$1,sum/na)}' | sed "1 i\SNVtype(rpk)\t$sample" > $path/${sample}.et1

cat $path/${sample}.2* | awk '{print ">seq_"NR"###"$2"\n"$1}' | $seqkit fx2tab -n -C A -C T -C C -C G | sed 's/###/\t/' | \
awk '{sum1+=$2*$3;sum2+=$2*$4;sum3+=$2*$5;sum4+=$2*$6}END{print "A\t"sum1"\nT\t"sum2"\nC\t"sum3"\nG\t"sum4}' > $path/${sample}.24

cut -f2 $path/${sample}.mut | sed 's/\//\n/g;s/:/\t/g' | cut -f3 | sort | uniq -c | grep -v "ins" | awk '{print $2"\t"$1}' | sort -V > $path/${sample}.22

while read name ct
do
	grep $name $path/${sample}.22 | grep -F -v ">$name" | awk -v na=$ct '{printf("%s\t%.4f\n",$1,1000*$2/na)}' >> $path/${sample}.23
done < $path/${sample}.24

sort -V $path/${sample}.23 | sed "1 i\SNVtype(rpk)\t$sample" > $path/${sample}.et2

rm -f $path/${sample}.2*
rm -f $path/${sample}.5 $path/${sample}.bn $path/${sample}.fa
