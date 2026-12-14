from common import *
import base64, re, mistune
md=Path('analysis_report.md').read_text()
md=re.sub(r'^\[.*$','',md,flags=re.M)
md=re.sub(r'^!\[.*$','',md,flags=re.M)
render=mistune.create_markdown(plugins=['table'])
sections=re.split(r'(?=^## )',md,flags=re.M)
def fig(key):
    p,=Path('figures').glob(key+'_*.png')
    data=base64.b64encode(p.read_bytes()).decode()
    return f'<figure id="fig{key}"><img alt="图 {key}" loading="lazy" src="data:image/png;base64,{data}"></figure>'
body=[]
for j,part in enumerate(sections):
    s=render(part)
    if j==3:s=s.replace('</h2>','</h2>'+fig('F'),1)
    if j==1:s+=fig('B')
    if j==3:s+=fig('E')
    if j==4:s+=fig('C')
    if j==5:s+=fig('G')+fig('D')
    body.append('<section id="s'+str(j)+'">'+s+'</section>')
body.append('<section id="s7"><h2>附图　全部有边的连通分量</h2><p>圆点表示 ERV，方块表示宿主基因。红、蓝、紫分别表示正向、负向和跨器官方向冲突。重叠配对使用虚线。完整图可在压缩包中打开矢量 PDF 放大查看。</p>'+fig('A')+'</section>')
body.append('<footer>位点使用 GRCh38 坐标。单器官检验采用 BH FDR &lt; 0.05 且 |偏 ρ| &gt; 0.30。单边权重为过线器官的绝对偏 ρ 总和除以该配对可评估器官数。方法、完整表格和复现代码见配套压缩包。</footer>')
html="""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>chr20 与人源 ERV 关联网络</title>
<style>
*{box-sizing:border-box}html{scroll-behavior:smooth}body{margin:0;color:#193249;background:#fff;font:17px/1.86 system-ui,"PingFang SC",sans-serif}
main,nav{max-width:1090px;margin:auto;padding:0 4%}nav{display:flex;gap:1.4em;overflow:auto;padding-top:18px;padding-bottom:15px;white-space:nowrap;font-size:15px}
header{background:#123447}a{color:#eef9fa;text-decoration:none}a:hover{text-decoration:underline}section{padding:22px 0;border-bottom:1px solid #d2e0e1}
h1,h2{line-height:1.42;letter-spacing:-.02em}h1{font-size:clamp(26px,4vw,38px);margin-bottom:.3em}h1+p,footer{font-size:14px;color:#52697b}h2{font-size:24px}strong{color:#0c7077}table{width:100%;white-space:nowrap;border-collapse:collapse;font-size:15px;line-height:1.65;font-variant-numeric:tabular-nums}td,th{padding:10px;border-bottom:1px solid #dae6e8}th{background:#19465c;color:white;text-align:left}tr:nth-child(even){background:#f2f8f9}figure{margin:30px auto 12px}img{display:block;width:100%;height:auto}footer{padding:24px 0 60px}.wrap{overflow:auto;margin:20px 0}
@media(max-width:680px){body{font-size:16px}h2{font-size:21px}td,th{padding:7px;font-size:14px}section{padding:12px 0}}
@media print{header{display:none}body{font-size:10pt}h2{break-after:avoid}figure,tr{break-inside:avoid}table{font-size:8pt;white-space:normal}td,th{padding:4pt}img{max-height:88vh;object-fit:contain}.wrap{overflow:visible}}
</style><header><nav>"""+''.join(f'<a href="#s{i}">{txt}</a>' for i,txt in enumerate(['结论','全局分布','目标排名','局部证据','同类比较','候选位点','论文表述','全图']))+'</nav></header><main>'+''.join(body).replace('<table>','<div class="wrap"><table>').replace('</table>','</table></div>')+'</main></html>'
assert html.count('data:image/png;base64,')==7 and html.count('<table>')==7 and len(sections)==7
Path('chr20_cis_network.html').write_text(html)
