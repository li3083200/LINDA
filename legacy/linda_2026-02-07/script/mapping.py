import sys
import csv
import glob
import re
import os
import subprocess
import shutil
import argparse

# パーサーを作る
parser = argparse.ArgumentParser(
    prog='本番',  # プログラム名
    usage='Search large indels and make primers to make markers that can identify varieties',  # システムのusage
    description='description',  # ヘルプ引数の前に表示される
    epilog='end',  # ヘルプ引数の後に表示される
    add_help=True,  # -h/–help オプションの追加
    )

parser.add_argument('-o','--out_place',
                    help='place of output path',)

parser.add_argument('-a', '--analysis_name',
                    help='analysis name (default = sv)',
                    default='sv')

parser.add_argument('-r', '--ref_file',
                    help='File name of the reference genome',)

parser.add_argument('-q', '--fastq',
                    help='File name of the fastq',)

# 引数を解析する
args = parser.parse_args()

reference = args.ref_file
fastq = args.fastq
vcf = args.out_place + '/' + args.analysis_name + '.vcf'

# #リファレンスにリードをマッピング
sam = args.out_place + 'mapped.sam'
if not os.path.isfile(sam):
    print('make sam')
    subprocess.run(f'minimap2 -t 2 -K 50M --sam-hit-only -ax map-pb {reference} {fastq} > {sam}', shell=True)

#samをbamファイルに変換
#「＠」でコア数を指定できる
bam = args.out_place + 'mapped.bam'
if not os.path.isfile(bam):
    subprocess.run(f'samtools view -bS {sam} > {bam}', shell=True)

#bamのフィルタリング
filt_bam = bam.replace('mapped','filt.mapped')
if not os.path.isfile(filt_bam):
    subprocess.run(f'samtools view -b -q 30 -F 4 {bam} > {filt_bam}', shell=True)

#ソートする
sorted_file = filt_bam.replace('filt','sorted')
if not os.path.isfile(sorted_file):
    subprocess.run(f'samtools sort {filt_bam} > {sorted_file}', shell=True)

#インデックス作成
if not os.path.isfile(sorted_file+'.bai'):
    subprocess.run(f'samtools index {sorted_file}', shell=True)

#SVcall(バージョンによりコマンドが異なり動かなくなることがあるので注意)
if not os.path.isfile(vcf):
    subprocess.run(f'sniffles -i {sorted_file} -v {vcf}', shell=True)







