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

parser.add_argument('-a', '--analysis_name',
                    help='analysis name (default = sv)',
                    default='sv')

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

# 引数を解析する
args = parser.parse_args()

print("vcf_filt.py")

vcf = args.out_place + '/' + args.analysis_name + '.vcf'
filtered_vcf = args.out_place + '/filt.recode.vcf'

# indelのみ → たぶんいらないコマンド
subprocess.run(f'vcftools --vcf {vcf} --recode --recode-INFO-all --out {args.out_place}/filt --keep-only-indels', shell=True)

#depthとSVLENの足切り → sniffles出力vcfのDRとDVの合計
ok_lows_list = []
with open(filtered_vcf) as filt_vcf:
    count = 0
    for recode in filt_vcf:
        count = count + 1
        if recode [0] == '#':
            ok_lows_list.append(recode)
        else:
            svtype = recode.split()[7].split(';')[1]
            svlen = abs(int(recode.split()[7][recode.split()[7].find('SVLEN') + 6:recode.split()[7].find('END') - 1]))
            depth = int(recode.split()[-1].split(':')[-2]) + int(recode.split()[-1].split(':')[-1])
            if depth >= args.depth and svlen >= args.smallest_sv and svlen <= args.largest_sv and not svtype == 'SVTYPE=BND':
                ok_lows_list.append(recode)

# #足切りにそぐわない行を削除
new_vcf = args.out_place +'/new.vcf'
with open(new_vcf,'w') as new:
    for item in ok_lows_list:
        new.write(item)









