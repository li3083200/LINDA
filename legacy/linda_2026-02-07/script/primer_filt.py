import glob
import os
import subprocess
import argparse

parser = argparse.ArgumentParser(
    prog='本番',  # プログラム名
    usage='Search large indels and make primers to make markers that can identify varieties',  # システムのusage
    description='description',  # ヘルプ引数の前に表示される
    epilog='end',  # ヘルプ引数の後に表示される
    add_help=True,  # -h/–help オプションの追加
    )

parser.add_argument('-o','--out_place',
                    help='place of output path',)

parser.add_argument('-c', '--cpu_int',
                    help='cpu number to use for mfeprimer',
                    default='4')

parser.add_argument('-m', '--memory_float',
                    help='memory percent to use for mfeprimer',
                    default='70')

parser.add_argument('-f', '--mfe_refs',
                    nargs = '*',
                    help='references of mfeprimer',)


parser.add_argument('-r', '--ref_file',
                    help='File name of the read genome',)




# 引数を解析する
args = parser.parse_args()

mfe_refs = args.mfe_refs
if mfe_refs[0] == '0':
    mfe_refs.pop(0)


mfe_refs.append(args.ref_file)
# print(mfe_refs)

primer3_output_dir = args.out_place + '/primer3_output/'
mfe_input_dir = args.out_place + '/mfe_input/'
mfe_output_dir = args.out_place + '/mfe_output/'

if not os.path.isdir(mfe_input_dir):
    os.mkdir(mfe_input_dir)
if not os.path.isdir(mfe_output_dir):
    os.mkdir(mfe_output_dir)

primer3_output_files = glob.glob(primer3_output_dir + '/*.txt')

for primer3_out in primer3_output_files:
    with open(primer3_out) as p_out:
        all_lines = [i.replace('\n','') for i in p_out.readlines()]
        SEQUENCE_ID = all_lines[0].split('=')[-1]
        PRIMER_PARE_NUM = int([i for i in all_lines if 'PRIMER_PAIR_NUM_RETURNED' in i][0].split('=')[-1])

        if PRIMER_PARE_NUM > 0:

            PRIMER_LEFT = [i for i in all_lines if 'PRIMER_LEFT_0_SEQUENCE' in i][0].split('=')[-1]
            PRIMER_RIGHT = [i for i in all_lines if 'PRIMER_RIGHT_0_SEQUENCE' in i][0].split('=')[-1]

            with open(mfe_input_dir + SEQUENCE_ID + '.fa','w') as mfe_input_file:

                fasta='>p1\n' \
                      '{}\n' \
                      '>p2\n' \
                      '{}'

                primer_fasta = fasta.format(PRIMER_LEFT,PRIMER_RIGHT)
                mfe_input_file.write(primer_fasta)

#indexの作成 実行済の場合は勝手にmfeprimerがスキップしてくれる
for mfe_ref in mfe_refs:
    subprocess.run(f'mfeprimer index -m {args.memory_float} -c {args.cpu_int} -i {mfe_ref}', shell=True)
    mfe_input_files = glob.glob(mfe_input_dir + '/*.fa')

    if not os.path.isdir(mfe_output_dir + mfe_ref.split('/')[-1]):
        os.mkdir(mfe_output_dir + mfe_ref.split('/')[-1])
        for mfe_fa in mfe_input_files:
            sv_name = mfe_fa.split('/')[-1].split('.fa')[0]
            out_name = mfe_output_dir + mfe_ref.split('/')[-1] + '/' + sv_name
            print(out_name)
            subprocess.run(fr'mfeprimer -c {args.cpu_int} -i {mfe_fa} -d {mfe_ref} -o {out_name}.mfe.txt', shell=True)


