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
                    help='File name of the read genome',)

parser.add_argument('-q', '--fastq',
                    help='File name of the fastq',)

parser.add_argument('-d','--depth',
                    help='read depth (default = 5)',
                    type=int,
                    default=5)

parser.add_argument('-l','--largest_sv',
                    help='max stracture variant length (default = 300)',
                    type=int,
                    default=300)

parser.add_argument('-s','--smallest_sv',
                    help='minimum stracture variant length (default = 200)',
                    type = int,
                    default=200)

parser.add_argument('-c', '--cpu_int',
                    help='cpu number to use for mfeprimer',
                    default='4')

parser.add_argument('-m', '--memory_float',
                    help='memory percent to use for mfeprimer',
                    default='70')

parser.add_argument('-p','--max_amp_num',
                    help='max amplicon number',
                    type=int,
                    default=10)

parser.add_argument('-f', '--mfe_refs',
                    nargs = '*',
                    help='references of mfeprimer',
                    default='0')

# 引数を解析する
args = parser.parse_args()

if not args.mfe_refs == '0':
    mfe_ref_list = ' '.join(args.mfe_refs)
else:mfe_ref_list = args.mfe_refs

# subprocess.run(f'python3 ./script/mapping.py  -o {args.out_place} -a {args.analysis_name} -r {args.ref_file} -q {fastq}', shell=True)

subprocess.run(f'python3 ./script/vcf_filt.py -d {args.depth} -s {args.smallest_sv} -l {args.largest_sv} -o {args.out_place} -a {args.analysis_name} ', shell=True)

subprocess.run(f'python3 ./script/make_primer.py -o {args.out_place} -r {args.ref_file}', shell=True)

subprocess.run(f'python3 ./script/primer_filt.py -o {args.out_place} -r {args.ref_file} -c {args.cpu_int} -m {args.memory_float} -f {mfe_ref_list}', shell=True)

subprocess.run(f'python3 ./script/output_csv.py -o {args.out_place} -p {args.max_amp_num}', shell=True)