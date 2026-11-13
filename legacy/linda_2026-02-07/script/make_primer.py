import glob
import os
import subprocess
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

parser.add_argument('-r', '--ref_file',
                    help='File name of the read genome',)



# 引数を解析する
args = parser.parse_args()

print("make_primer.py")

reference = args.ref_file
new_vcf = args.out_place +'/new.vcf'
one_line_genome = args.out_place + '/ref.oneline.fa'
primer3_input_dir =  args.out_place + '/primer3_input/'

#one line genome作る
#seq kit で回避可能かも

with open(reference) as ref:
    new_line_data = ref.read()
    text = new_line_data.replace('\n', '')
    text = text.replace('\r', '')

    with open(one_line_genome, 'w') as one_line:
        one_line.write(text)

#primer3のインプットファイル作成
#IDがなかったら途中終了する

if not os.path.isdir(args.out_place + '/primer3_input'):
    os.mkdir(args.out_place + '/primer3_input')
if not os.path.isdir(args.out_place + '/primer3_output'):
    os.mkdir(args.out_place + '/primer3_output')

#プロダクトサイズの幅要検討
with open(one_line_genome) as one_line_data:
    all_genome = one_line_data.read()
    with open(new_vcf) as new:
        for recode in new:
            if not recode [0] == '#':
                SEQUENCE_ID = recode.split()[2]
                CHROM = recode.split()[0]
                POS = int(recode.split()[1])
                SVLEN = abs(int(recode.split()[7][recode.split()[7].find('SVLEN') + 6:recode.split()[7].find('END') - 1]))
                SVTYPE = recode.split()[7][recode.split()[7].find('SVTYPE') + 7:recode.split()[7].find('SVLEN') - 1]

                input_text = 'SEQUENCE_ID={0}\n' \
                             'SEQUENCE_TEMPLATE={1}\n' \
                             'SEQUENCE_TARGET={2}\n' \
                             'PRIMER_TASK=generic\n' \
                             'PRIMER_PICK_LEFT_PRIMER=1\n' \
                             'PRIMER_PICK_INTERNAL_OLIGO=0\n' \
                             'PRIMER_PICK_RIGHT_PRIMER=1\n' \
                             'PRIMER_OPT_SIZE=25\n' \
                             'PRIMER_MIN_SIZE=20\n' \
                             'PRIMER_MAX_SIZE=30\n' \
                             'PRIMER_PRODUCT_SIZE_RANGE=45-5000\n' \
                             'PRIMER_EXPLAIN_FLAG=1\n' \
                             '='

#プライマーは変異の前後10塩基より外側に設計する

                if SVTYPE == 'DEL':
                    SEQUENCE_TEMPLATE = all_genome[all_genome.find(CHROM) + POS + len(CHROM) - 50 : all_genome.find(CHROM) + POS + SVLEN + len(CHROM) + 50]
                    SEQUENCE_TARGET = '40,' + str(SVLEN + 10)
                    input_text = input_text.format(SEQUENCE_ID,SEQUENCE_TEMPLATE,SEQUENCE_TARGET)
                    with open(primer3_input_dir + SEQUENCE_ID + '.input.txt','w') as inp:
                        inp.write(input_text)

                else:
                    SEQUENCE_TEMPLATE = all_genome[all_genome.find(CHROM) +  POS + len(CHROM) - 50 : all_genome.find(CHROM) + POS + len(CHROM) + 50]
                    SEQUENCE_TARGET = '40,20'
                    input_text = input_text.format(SEQUENCE_ID,SEQUENCE_TEMPLATE,SEQUENCE_TARGET)
                    with open(primer3_input_dir + SEQUENCE_ID + '.input.txt','w') as inp:
                        inp.write(input_text)

#プライマーの設計。後に行をキーに配列を取得するのでERRORファイルは消しておく

primer3_input_files_list = glob.glob(primer3_input_dir + '/*.txt')
for inps in primer3_input_files_list:
    output_name = inps.replace('input','output')
    subprocess.run(f'primer3_core < {inps} > {output_name}', shell=True)
    with open(output_name) as primer3_out:
        all_lines = primer3_out.readlines()
        if 'PRIMER_ERROR' in all_lines[-2]:
            os.remove(output_name)



