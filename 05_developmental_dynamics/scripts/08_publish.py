from pathlib import Path
import re,base64,html,hashlib,zipfile,mistune
md=mistune.create_markdown(plugins=['table'])
body=md(Path('analysis_report.md').read_text())
toc=[]
def headings(m):
 name=m[1];n=len(toc)+1; toc.append(f'<a href="#sec{n}">{name}</a>')
 return f'<h2 id="sec{n}">{name}</h2>'
body=re.sub('<h2>(.*?)</h2>',headings,body)
def embed(m):
 src=m[1]; data=base64.b64encode(Path(src).read_bytes()).decode()
 return 'src="data:image/png;base64,'+data+'"'
body=re.sub('src="(figures/[^"]+png)"',embed,body).replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>')
header='''<!DOCTYPE html><html lang="zh-CN"><meta charset="utf-8"><title>chr20 发育表达与邻基因关联</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>
*{box-sizing:border-box}html{scroll-behavior:smooth;scroll-padding-top:30px}body{margin:0;background:#f5f8f9;color:#1b3646;font:16px/1.86 "PingFang SC","Microsoft YaHei",sans-serif}main{max-width:1200px;margin:auto;display:grid;grid-template-columns:205px minmax(0,1fr);gap:32px;padding:42px 24px}aside{position:sticky;align-self:start;top:32px;font-size:14px}aside b{display:block;color:#0a7174;letter-spacing:1px;margin-bottom:16px}a{display:block;text-decoration:none;color:#416172;border-top:1px solid #dce4e5;padding:10px 0;line-height:1.6}a:hover{color:#b3481b}article{background:white;min-width:0;padding:32px 42px;border-top:5px solid #0a7779}h1{font-size:30px;line-height:1.45;margin:.2em 0 .35em}h1+p{color:#587082;margin:0 0 34px;font-size:14px}h2{color:#10686a;font-size:23px;margin-top:2em;border-bottom:1px solid #d6e5e5;padding-bottom:9px}h3{font-size:18px}strong{color:#103e50}img{max-width:100%;height:auto;cursor:zoom-in}img.zoom{width:96vw;max-width:96vw;max-height:95vh;position:fixed;inset:0;object-fit:contain;margin:auto;z-index:2;background:white;box-shadow:0 0 0 100vmax #1237;cursor:zoom-out}.scroll{overflow:auto}table{font-size:13.3px;line-height:1.5;width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}th{background:#e4f2f1}td,th{padding:9px 7px;border-bottom:1px solid #e4ebee;white-space:nowrap}tr:nth-child(even){background:#f7fafb}p{overflow-wrap:anywhere}@media(max-width:900px){main{display:block;padding:10px}aside{position:static;margin:15px}article{padding:16px}h1{font-size:23px}}@media print{aside{display:none}main,article{display:block;padding:0}h2,h3{break-after:avoid}img,tr{break-inside:avoid}body{font-size:11pt}table{font-size:8pt}.scroll{overflow:visible}}</style>
<main><aside><b>ERV　/　05　 人源位点</b>'''
doc=header+''.join(toc)+'</aside><article>'+body+'''</article></main><script>for(const img of document.images)img.onclick=()=>img.classList.toggle("zoom");document.onkeydown=e=>{if(e.key==="Escape")for(const img of document.images)img.classList.remove("zoom")}</script></html>'''
assert doc.count('src="data:image/png')==10 and 'src="figures/' not in doc and doc.count('<table>')==5
Path('chr20_developmental_review.html').write_text(doc)
Path('audit/report_renderer.txt').write_text('mistune '+mistune.__version__+'\n')
target=Path('chr20_developmental_dynamics_20261214.zip')
def included(path):return path.is_file() and not any(x.startswith('.') or x=='__pycache__' for x in path.parts) and path not in [target,Path('SHA256SUMS.txt')] and path.suffix!='.pyc'
files=sorted(p for p in Path('.').rglob('*') if included(p))
Path('SHA256SUMS.txt').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.as_posix()+'\n' for p in files))
with zipfile.ZipFile(target,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for p in files+[Path('SHA256SUMS.txt')]:z.write(p,'05_developmental_dynamics/'+p.as_posix())
with zipfile.ZipFile(target) as z:
 assert z.testzip() is None
 print(len(z.namelist()),'entries; verified',target.stat().st_size)
