from pathlib import Path
import csv,json,base64
root=Path(__file__).parent
figs=[]
for key,caption in [
    ('06_pi_fst','三组中 Sh 的事件 π 最高，So 与 Ss 之间的 FST 最高。27.0–27.5 Mb 的 π 峰只含 255 个图变异事件，需结合下方覆盖度曲线。'),
    ('07_xpclr','单个网格最高分在 25,561,798 bp。最高 W 区间在 24,628,050–24,665,250 bp，其峰点距离最近标记约 12 kb。金色区域由原算法赋零。'),
    ('09_dxy','主分析的 205 个负窗口中，149 个经对照仍为负，39 个转正，17 个缺乏对照数据。右下图金色点代表对照中少于 100 个有效事件的窗口。'),
    ('10_pcadapt','虚线表示各组 Bonferroni 阈值。背景只画每 kb 最强信号，离群点全部展示。两组纵轴刻度不同。Ss 在 36–38 Mb 共有 179 个离群标记。')]:
    img=base64.b64encode(Path(key+'.png').read_bytes()).decode()
    figs.append('<figure><figcaption>'+caption+'</figcaption><img alt="'+key+'" src="data:image/png;base64,'+img+'"></figure>')
with open('Chr08.aligned.50kb.tsv') as f:
    data=[{k:(v if k in ('DxyStatus','Chrom') else None if v=='NA' else float(v)) for k,v in r.items()} for r in csv.DictReader(f,delimiter='\t')]
assert len(data)==1256 and data[281]['Start']==14050000
page=(root/'index.template.html').read_text().replace('@@FIGS@@','\n'.join(figs)).replace('@@ROWS@@',json.dumps(data,allow_nan=False,separators=(',',':')))
assert '@@' not in page
Path('index.html').write_text(page)
print("offline page:",len(data),"intervals,",len(figs),"images,",len(page.encode()),"bytes")
