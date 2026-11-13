import csv
import glob
import os
import subprocess
import argparse
from importlib.metadata import files
from pickle import FALSE
from posixpath import split

import pandas as pd

parser = argparse.ArgumentParser(
    prog='本番',  # プログラム名
    usage='Search large indels and make primers to make markers that can identify varieties',  # システムのusage
    description='description',  # ヘルプ引数の前に表示される
    epilog='end',  # ヘルプ引数の後に表示される
    add_help=True,  # -h/–help オプションの追加
    )

parser.add_argument('-o','--out_place',
                    help='place of output path',)

parser.add_argument('-p','--max_amp_num',
                    help='max amplicon number',
                    type=int,
                    default=10)


# 引数を解析する
args = parser.parse_args()

print('output_csv.py')

new_vcf = args.out_place +'/new.vcf'
mfe_output_dir = args.out_place + '/mfe_output/'

mfe_dirs = os.listdir(mfe_output_dir)


for ref in mfe_dirs:
    mfe_output_files = glob.glob(mfe_output_dir + ref.split('/')[-1] + '/*.txt')
    ID_list = [i.split('/')[-1].replace('.mfe.txt','') for i in mfe_output_files]

    result_file = args.out_place + '/' + ref.split('/')[-1] + '.linda.result.csv'

    # プライマーを複数のfastaにマッピングして、増幅サイズを記載する。
    column = {'CHROM':[],'POS':[],'SV_ID':[],'REF':[],'ALT':[],'SVTYPE':[],'SVLEN':[],'GT':[],'GQ':[],'REF_DEPTH':[],'ALT_DEPTH':[],'F_PRIMER':[],'R_PRIMER':[],'AMP_NUM':[]}

    with open(new_vcf) as new:
        for recode in new:
            if not recode [0] == '#':
                sv_id = recode.split()[2]
                if sv_id in ID_list:
                    chrom = recode.split()[0]
                    pos = recode.split()[1]
                    ref = recode.split()[3]
                    alt = recode.split()[4]
                    svtype = recode.split()[7][recode.split()[7].find('SVTYPE') + 7 : recode.split()[7].find('SVLEN') - 1]
                    svlen = recode.split()[7][recode.split()[7].find('SVLEN') + 6:recode.split()[7].find('END') - 1]
                    gt = recode.split()[-1].split(':')[0]
                    gq = recode.split()[-1].split(':')[1]
                    ref_depth = recode.split()[-1].split(':')[2]
                    alt_depth = recode.split()[-1].split(':')[3]

                    mfe_output = [i for i in mfe_output_files if sv_id in i][0]
                    with open(mfe_output) as mfe:
                        text_list = mfe.readlines()

                        f_primer = text_list[5].split()[1]
                        r_primer = text_list[6].split()[1]

                        amp_num = [i for i in text_list if 'potential amplicons' in i][0].split()[3]
                        hairpin = [i for i in text_list if 'Hairpin List' in i][0].split()[-1].translate(str.maketrans({'(':None,')':None}))
                        dimer = [i for i in text_list if 'Dimer List' in i][0].split()[-1].translate(str.maketrans({'(': None, ')': None}))

                        # print(hairpin,dimer,amp_num)
                        if int(hairpin) + int(dimer) == 0 and int(amp_num) <= args.max_amp_num:

                            column['CHROM'].append(chrom)
                            column['POS'].append(pos)
                            column['SV_ID'].append(sv_id)
                            column['REF'].append(ref)
                            column['ALT'].append(alt)
                            column['SVTYPE'].append(svtype)
                            column['SVLEN'].append(svlen)
                            column['GT'].append(gt)
                            column['GQ'].append(gq)
                            column['REF_DEPTH'].append(ref_depth)
                            column['ALT_DEPTH'].append(alt_depth)
                            column['F_PRIMER'].append(f_primer)
                            column['R_PRIMER'].append(r_primer)
                            column['AMP_NUM'].append(amp_num)

    df=pd.DataFrame(column)
    df.to_csv(result_file,index=False)








# print(df)
#
# with open(result_file) as result:
#     all_result = result.read()
#     print(all_result.split())
#
#
#
#
# other_refs = [mfe_output_dir + i for i in mfe_dirs if not i == first_ref]
# # print(other_refs)
# # mfeprimerはアンプリコンが0ヒットでもファイルを出力する → どのリファレンスでも出力ファイル数は一致する
# # ダイマーやヘアピンがあると以降の行がずれる
# for x in other_refs:
#     other_mfe_files = glob.glob(x + '/*.txt')
#     other_info = []
#
#     for y in other_mfe_files:
#         with open(y) as file:
#             lines = file.readlines()
#             other_amp_num = [i for i in lines if 'potential amplicons' in i][0].split()[3]
#             # print(y,other_amp_num)
#
# # other_amp_num 0 はヒットなしの意
#
#             if int(other_amp_num) > 0:
#                 ampid_line = 0
#                 count = 0
#                 for a in lines:
#                     count = count + 1
#                     if 'AmpID' in a:
#                         ampid_line = count
#
#                 first_amp = lines[ampid_line + 2]
#                 # print(first_amp)
#
#                 other_sv_id = y.split('/')[-1].split('.mfe')[0]
#                 other_chrom = first_amp.split()[1]
#                 other_svlen = first_amp.split()[2]
#
#                 info_list =[other_sv_id,other_amp_num,other_chrom,other_svlen]
#                 other_info.append(info_list)
#
#     print(other_info)


