"""Build two illustrated, bilingual companion editions.
Chromium sets the type. The original numerical PDF plates remain vector objects.
"""
from paths import *
from reader_text import plates
import pandas as pd,numpy as np
import html,shutil,os,sys,io
import pypdf
from pypdf import PdfWriter,PdfReader,Transformation
from playwright.sync_api import sync_playwright
R=ROOT/'report';R.mkdir(exist_ok=True)
assets=R/'assets';assets.mkdir(exist_ok=True)
M=Path(os.environ.get('TITAN_3D',str(ROOT/'model_library')))
refs={q['key']:q for q in read_json(ROOT/'paper/References.json')}
def start():
 for a in ['Animal','Anatomy','Paths','Face','Acro_sail_mass','Tyrannosaurus_mass']:
  p=M/'Previews'/(a+'.png')
  if p.exists():shutil.copyfile(p,assets/p.name)
def he(t):return html.escape(str(t),quote=True)
def chunks(texts,kind='list'):
 return '<div class="'+kind+'">'+''.join(f'<section><b>{h}</b><p>{s}</p></section>'for h,s in texts)+'</div>'
def note(l,s):return f'<p class="block"><b>{l}</b>　{s}</p>'
def chunk(l,s):return f'<div class="chunk"><h3>{l}</h3><p>{s}</p></div>'
def columns(a,b):return '<div class="two panes">'+''.join(f'<section><h3>{h}</h3><p>{t}</p></section>'for h,t in [a,b])+'</div>'
def img(name):return f'<img class="hero" src="assets/{name}.png" alt="{he(name)}">'
def cap(t):return '<p class="caption">'+t+'</p>'
def datafiles(keys):
 links=[]
 for k in keys:
  part='results' if (ROOT/'results'/(k+'.csv')).is_file() else 'data/derived'
  assert (ROOT/part/(k+'.csv')).is_file(),k
  links.append(f'<a href="../{part}/{k}.csv">{k}.csv</a>')
 return '<p class="datafile"><b>CSV</b> '+' '.join(links)+'</p>'
def tab(headers,rows):
 return '<div class="table"><table><thead><tr>'+''.join('<th>'+s+'</th>'for s in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(s)+'</td>'for s in row)+'</tr>'for row in rows)+'</tbody></table></div>'
def text(t):return '<p>'+t+'</p>'
def edition(en):
 T=lambda z,e:e if en else z
 title=T('背上的山','The Mountain on Its Back')
 language=T('zh-CN','en')
 name=T('TITAN-ZH','TITAN-EN')
 pages=[];titles=[];ids=[]
 def link(k):return '../lab/TITAN-Lite.html'+('?en'if en else '')+'#'+k
 def page(slug,topic,head,stand,body,exp='support',style='topic'):
  i=len(pages)+1
  base=T('高棘龙的背部力学','The mechanics of a high back')
  if slug.startswith('fig'):topic=T('图 ','FIG. ')+slug[3:]+'　/　'+topic
  top=f'<div class="top"><a href="#index"><b>TITAN <i> / {base}</i></b></a><span>{topic}</span></div>'
  foot=f'<div class="bottom"><em>Acrocanthosaurus atokensis</em><a href="{link(exp)}">'+T('进入对应实验','Open the experiment')+' ↗</a><div class="count">18 DEC 2026　<b>'+str(i).zfill(2)+'</b></div></div>'
  pages.append(f'<article id="{slug}" class="page {style}">'+top+f'<h2>{head}</h2><p class="lead">{stand}</p>'+body+foot+'</article>')
  titles.append(head);ids.append(slug)
 q=pd.read_csv(DATA/'guide_nodes.csv').query('species=="acro"')
 rail='<div class="rail">'+''.join(f'<b style="height:{v:.4f}mm"></b>'for v in 11*q.high_height_m)+'</div>'
 cover=f'<article id="cover" class="page cover"><div class="mast"><strong>PROJECT TITAN</strong><span>Acrocanthosaurus atokensis</span></div>'+rail+'<h1>'+title+'</h1><h2>'+T('高棘龙的高背，能否抵消自身的代价？','Could the high back of <i>Acrocanthosaurus</i> pay for itself?')+'</h2>'
 cover+='<div class="photo">'+img('Animal')+'</div>'+cap(T('假设性外观复原　·　体色与软组织轮廓未由化石确定','Illustrative restoration. Color and soft tissue contours are hypothetical.'))
 cover+='<div class="notes"><p>'+T('同一排高耸的神经棘，既能减轻肌肉负担，也能让背部更容易弯曲。','The same tall spines can spare muscle force and make part of the back easier to bend.')+'</p><div class="edition"><b>'+T('中文图文研究报告','ILLUSTRATED RESEARCH COMPANION')+'</b><br>'+T('研究草稿　·　未经同行评议','Research draft　/　Not peer reviewed')+'<br>18 DEC 2026　/　1.4</div></div></article>'
 pages.append(cover);titles.append(title);ids.append('cover')
 def art(k):
  sk=str(k);d=plates[sk];topic=d['section'][int(en)];h,lead,legend,a,b,c,f=d['texts'][int(en)]
  legend=legend.replace('读图　','')
  url='../figures/Figure'+sk+'_2col'
  shape=f'<div data-plate="{sk}" class="canvas"><a href="{url}.pdf"><img src="{url}.png" alt="{he(legend)}"></a></div>'
  body=shape+cap('<b>'+T('读图','Reading the figure')+'</b>　'+legend)+columns((a,b),(c,f))+datafiles(d['sources'])
  page('fig'+sk,topic,h,lead,body,d['page'],'art')
 page('index',T('研究结论','AT A GLANCE'),T('先决定要测量什么','One back, four different tests'),
 T('在一组明确的力学条件下，高背可以参与支撑。没有证据表明它在各类运动中都能抵消自身的质量和惯量代价。','The models identify a conditional support mechanism. They give no basis for assuming that it always pays back the mass and inertia it adds.'),
 img('Anatomy')+cap(T('上图为位置示意。长肌束、椎骨和肢骨均为几何代理，未经逐块化石配准。','Anatomical guide with schematic bundles and bones. Individual fossil elements have not been registered to this image.'))+
 chunks([
  (T('力量','Force'),T('允许背部支点变形时，假设的高位伸肌路径使站立峰值张力从 <strong>205.6 降到 100.0 kN</strong>。同一试验里，内部棘根的峰值弯矩接近翻倍。','With flexible supports, a high active path cuts the standing peak from <strong>205.6 to 100.0 kN</strong>. The largest interior base moment nearly doubles.')),
  (T('抗弯','Bending'),T('平缓弯曲时，高位共享连接系统的刚度为低位的 <strong>3.74 倍</strong>。相邻关节交替转动时降至 <strong>0.32 倍</strong>。','The high shared system is <strong>3.74 times</strong> as stiff under a broad bend. That ratio falls to <strong>0.32</strong> when neighboring joints alternate.')),
  (T('承载','Support'),T('装架轮廓拟合模型接回骨盆并设 3% 自由缩短后，高位在最弱一节仅抵消 <strong>9.96%</strong> 重力矩。未抵消的部分仍需其他结构承担。','With the pelvis connected and 3% free shortening, the high path offsets <strong>9.96%</strong> of gravity demand at its weakest gap. Other structures must carry the remainder.')),
  (T('行走','Walking'),T('增加约 406 kg 的高位被动构型，在 <strong>47 组</strong>接触可行的配对轨迹中均多做正功。等质量缩放后方向反转。','The passive high body adds about 406 kg. It requires more positive work in <strong>47 eligible pairs</strong>. Uniform mass matching reverses the direction.'))
 ])+note(T('结论边界','Limit'),T('没有据此认定背上主要是肌肉、脂肪、薄帆或某种韧带，也未确定这种形态为何演化。','No tissue identity or evolutionary cause follows from a mechanically possible role.'))+
 '<nav class="indexlist">INDEX_LINKS</nav>',style='topic index')
 page('evidence',T('证据等级','EVIDENCE'),T('从化石到可计算的背','From an observation to a model'),
 T('没有直接检查标本。下列信息来自原始描述、发表的装架和体积分段，或本研究的试验假设。三类证据能回答的问题不同。','No original specimen was examined. Measurements reported from fossils, published mounted reconstructions and modeling choices each carry different evidential weight.'),
 '<img class="hero" style="height:66mm" src="../figures/source_overlay.png" alt="Mount landmarks">'+
 cap(T('Dempsey 等（2025）补图 S1C 局部，CC BY 4.0。橙点为图中棘顶，绿点为推定椎弓上界，蓝点为估计转轴，标记由本研究添加。','Detail from Dempsey et al. (2025), fig. S1C, CC BY 4.0. Added dots mark visible tips, uncertain arch limits and estimated axes.'))+
 chunks([
 (T('文献实测','Reported'),T('Stovall 与 Langston（1950，第 710 页）描述一根背部序位不明的孤立神经棘。残长约 300 mm，基部前后径 76 mm，顶端 98 mm。残长不能代表完整高度。','An isolated dorsal spine of uncertain position preserves about 300 mm. Its reported breadth is 76 mm near the base and 98 mm at the tip (Stovall and Langston 1950, p. 710). Its complete height is unknown.')),
 (T('跨个体换算','Scaled'),T('Currie 与 Carpenter（2000，表 1）列出两件个体的股骨长。将 76 mm 乘以 1277/1153 得到 84.17 mm。该数值依赖等比例换算。','Femora of 1277 and 1153 mm in Currie and Carpenter (2000, table 1) give a working depth of 76 × 1277/1153 = 84.17 mm. This assumes proportional scaling across specimens.')),
 (T('装架重建','Reconstructed'),T('以 NCSM 14345 为主的装架包含修复。侧视图中十个可分辨轮廓的投影宽度约为 60–134 mm。扫描复原架和扫描原始化石的含义不同。','A mount based mainly on NCSM 14345 contains restorations. Ten resolvable supports have projected widths of 60–134 mm. A scan of a restored mount retains the choices of its builders.')),
 (T('研究假设','Assumed'),T('横宽 40 mm、有效弹性模量 9.8 GPa、接触区占自由高度上五分之一、缩短率及端部约束均为试验设定。','Width of 40 mm, effective modulus of 9.8 GPa, an upper-fifth contact patch, rest lengths and end supports are experimental choices.'))
 ])+datafiles(['mount_route','mount_sections']),exp='check',style='topic tight')
 art(1)
 mass=pd.read_csv(RES/'mass_scenarios.csv').query('matching=="native"').set_index('profile')
 force=pd.read_csv(RES/'statics.csv').query('load=="stand" and matching=="native"').set_index('profile')
 labels=T(['低背对照','薄帆','脂肪隆起','发达背肌','韧带支撑','混合构型'],['Low','Thin','Fat','Muscle','Ligament','Mixed'])
 rows=[]
 for j,k in enumerate(['short','sail','fat','muscle','ligament','mixed']):
  u,v=mass.loc[k],force.loc[k]
  rows.append([labels[j],f'{u.kg:,.0f}',f'{u.Ipitch:,.0f}',f'{v.root_arm_m*1e3:.0f}',f'{v.peak_extensor_N/1e3:.1f}',f'{v.required_muscle_kg:.1f}'])
 page('mass',T('六种复原','SIX ALTERNATIVES'),T('同样的体重，不同的用途','Two roles at the same mass'),
 T('先把高背带来的质量变化与力臂变化分开。下表把各构型放在同一站姿下，暂时固定肌肉路径。','Separate added mass from leverage. All six scenarios below hold the same pose with fixed paths before post flexure.'),
 tab(T(['构型','质量 kg','俯仰惯量¹','力臂 mm','峰值 kN','肌量 kg'],['Body','Mass kg','Pitch I¹','Arm mm','Peak kN','Muscle kg']),rows)+
 cap(T('¹ 绕全身质心，单位 kg·m²。力臂取最靠骨盆的活动切面。肌量是按 3° 行程估算的最低等效需求，不能用作动物肌肉重量的估计。','¹ About the mass center in kg m². Arm at the first mobile cut. Muscle denotes equivalent minimum demand at 3° excursion. The living animal’s muscle mass is unknown.'))+
 img('Paths')+cap(T('橙色为高位连接示意，蓝绿色为低位路径。模型中的支点只表示机械位置。','Schematic high and low routes in orange and teal. Each post marks a mechanical station.'))+
 columns((T('同一个厚背','A shared thick body'),T('脂肪与肌肉方案都取厚端点。前者沿用低位肌肉力臂，后者使用多出高度的 60%。这避免了把体重带来的变化归给肌肉走向。','The fat and muscle scenarios share a thick envelope. One retains basal leverage. The other captures 60% of excess height. Their mass difference is exactly zero.')),(T('中间构型','Intermediate bodies'),T('高位韧带采用 10% 厚端点插值，混合方案采用 55%。这些是质量矩阵的插值权重，与组织比例没有一一对应关系。','The high ligament and mixed bodies interpolate 10% and 55% of the way from thin to thick. These weights apply to mass moments, with no assigned tissue fractions.')))+datafiles(['mass_scenarios','statics']),style='topic route')
 art(2)

 page('theory',T('解析检验','ANALYTICAL CHECK'),T('为什么会有一个合适的高度','Why a taller post can be too tall'),
 T('考虑一排等高、等间距的直立支点。只保留微小转角和仍然张紧的连接，就能把端部约束、软组织延伸和支点弯曲分开。','For a row of identical upright supports, small rotations and taut links let us separate soft tissue stretch from deformation of the supports.'),
 chunk(T('从一节到一排','From a link to a row'),T('用 q 表示关节转角，R 把转角换算为路径长度变化。A 的对角元是连接长度除以轴向刚度。C 描述受力后支点如何位移，D 把两端位移投影到拉力线上。消去支点位移后，整段的材料刚度为','Let q contain joint rotations and R their projection into link extensions. A holds each link’s length divided by axial rigidity. C maps contact force to displacement. D projects endpoint differences along each link. Eliminating these displacements gives the material stiffness.'))+
 '<div class="eqn"><i>K</i> = <i>R</i>ᵀ (<i>A</i> + <i>D C D</i>ᵀ)⁻¹ <i>R</i></div>'+
 chunk(T('用一种弯曲形状来比较','For one bend pattern'),T('令 N 为间隙数，k 由 1 递增到 N。各节按正弦分布转动。相邻拉力差造成的弯曲惩罚，由 λ 决定。力臂为 h，棘根高出转轴 b，自由长度 d = h − b。','Let N count gaps and k run from 1 to N. For a sine pattern, λ weights the penalty from adjacent force differences. The arm is h, the root lies b above the joint, and the free height is d = h − b.'))+
 '<div class="eqn"><i>λ</i><sub>k</sub> = 2 − 2 cos[π<i>k</i> / (<i>N</i> + 1)]<br><i>K</i><sub>k</sub> = <i>h</i>² / [<i>L</i> / (<i>EA</i>) + <i>λ</i><sub>k</sub> <i>d</i>³ / (3<i>EI</i>)]</div>'+
 columns((T('有利的一边','The favorable term'),T('L 是连接长度，EA 是其轴向刚度。若把支点看作完全刚性，增加 h 提高刚度，收益与高度的平方成正比。','L is link length and EA its axial rigidity. With rigid posts the stiffness rises with the square of the moment arm.')),(T('代价的一边','The opposing term'),T('EI 是支点的抗弯刚度。支点顺应性按自由长度的三次方增长，交替弯曲的 λ 又更大。两者共同削弱提高力臂的收益。','EI is post bending rigidity. Compliance grows with the cube of free height. Alternating patterns have larger λ and amplify that penalty.')))+
 '<div class="eqn"><i>d</i>³ + 3<i>b d</i>² = 6<i>EI L</i> / (<i>λ</i><sub>k</sub> <i>EA</i>)</div>'+
 note(T('导数为零的条件','At the stationary point'),T('在截面不变、材料不变、关节高度不变的理想模型中，这一方程给出刚度最大时的自由高度。改变弯曲方式就改变答案。它不等于某种动物的最优演化高度。','This gives the free height of maximum stiffness for fixed section, material and root offset. A different bend gives a different answer. Evolutionary optimality cannot be read from this equation.'))+datafiles(['uniform_theory','sharing','long_links']),'bend',style='topic pale')
 for k in [3,4,'S1',5,'S3','S2',6,'S4','S5','S6',7,8]:art(k)
 page('records',T('可证伪性','PREDICTION RECORD'),T('保留没有通过的预测','Keeping the failures visible'),
 T('探索后，在查看对应结果前，把规则、阈值和输入写入本地快照。12 个快照均可核验哈希。公开论文摘要、先前知识和早期模型结果不可能从研究者的背景中剔除。','After exploration, rules, thresholds and inputs were saved in twelve locally hashed snapshots before the corresponding outcomes were scored. Prior literature and earlier model results were already known.'),
 chunks([
 ('B1',T('重新拟合扩张系数后，13 只鸟和 7 只鳄类的 67 条留出分段记录中，躯干绝对百分比误差中位数为 18.64%，颈部为 28.73%。头部用未经扩张的凸包反而更准。一条鸵鸟颈记录高估约 586%。','A new volume rule was tested on 67 segments from 13 birds and seven crocodylians. Median absolute errors are 18.64% for the torso and 28.73% for the neck. Bare hulls do better for the head. A single ostrich neck is overpredicted by 586%.')),
 ('B2 / B4',T('鳄鱼的斜率下降接近阈值，鸵鸟的活动度频次预测失败。两项都没有测量“同一根棘突两侧共享载荷”的程度。','The crocodile slope change lies close to the threshold. Ostrich excursion frequency misses its target. Neither test measures how opposite attachments share a single spine.')),
 ('B3',T('早期的同装架模型为 6,177 kg。这里的薄型重了 16.6%，质心向尾侧偏 9.7 cm。来源重叠，不能作为独立标本。整身俯仰惯量未见可比数值，标记为不可评分。','The earlier mount-based mass was 6177 kg. Our thin body is 16.6% heavier and its center lies 9.7 cm farther caudally. The scan is shared. A comparable whole-body pitch inertia could not be scored.')),
 ('S1 / J2',T('早期 8,192 个保留组合全部出现伸肌力下降、关节轴处弯矩上升。扩大设计范围后出现反例。交叉连接“抬高后更抗扭”的预测也失败。','All 8192 early held-back simulations gave lower force and higher joint-level bending. A broader design admits counterexamples. Raising crossed links failed to improve twist resistance in the reference test.')),
 ('W / R5',T('接触力的共同混合仍需更多总正功。按相同比例承担各节重力矩的预测方向错误。允许起始松弛后结果依然不利于高位。','Common force mixtures retain a positive work increment. Elevation fails to increase proportional gravity support. Even allowing initially slack links leaves the high route behind.')),
 ('M3',T('预测至少半数步态的平衡质量上下限相差两倍以上。实际只有 9/47 达到。','Only nine of 47 motions showed the predicted twofold range of attainable masses at parity. At least half were expected.'))
 ])+note(T('本地冻结的含义','Scope of a snapshot'),T('哈希能检查存档是否改变，不能证明首次获知结果的时点。这里没有外部时间戳或公开预注册。计算预测和生物数据检验须分别解读。','Hashes detect later changes. They cannot establish when an analyst first saw an outcome. No independent timestamp or public preregistration is claimed. Computational predictions and animal tests are separate.')),'check',style='topic tight')
 page('next',T('科学判断','INTERPRETATION'),T('最值得补上的三项证据','Three measurements that matter'),
 T('现有结果支持一条有条件的力学解释。它既不能确定高背里的组织，也不能排除多种用途共存。接下来值得优先改变的是证据质量。','The model supports a conditional mechanism. It leaves room for several tissue arrangements and multiple functions. Three observations would sharply constrain the interpretation.'),
 img('Face')+cap(T('示意复原的头颈局部。体色、花纹和表面细节只用于帮助定位。','Detail of the illustrative head and neck. Color, pattern and external details are conjectural.'))+
 chunks([
 (T('相邻附着面','Adjacent faces'),T('在同一件标本上连续记录各棘突两侧的可疑附着区，保存比例尺和损伤信息。检验高度差是近似固定毫米数，还是随支点高度成比例。','Map suspected attachments on both faces of consecutive spines within one individual. With scale and damage recorded, test whether offsets stay constant in millimeters or scale with height.')),
 (T('棘根与骨盆','Roots and pelvis'),T('扫描棘根、椎弓和骶部过渡区，量出皮质分布、气腔及相邻支点的连续性。切断一段复原的边界可能成为全模型最柔软的位置。','Image the roots, arches and sacral transition. Determine cortical distribution, pneumatic spaces and continuity. A truncation imposed during reconstruction can become the most compliant location in the model.')),
 (T('独立实验','Independent test'),T('在合法取得的现生主龙类标本上，以相同转角范数施加平缓与交替弯曲，逐节测量力矩，再改变骨盆侧约束。预先保留一部分姿态用于外部验证。','In an extant archosaur preparation, impose broad and alternating bends at equal angular norm. Measure joint moments, vary terminal restraint and reserve postures for validation.'))
 ])+note(T('目前能回答的','Current inference'),T('高位附着有可能节省肌力，效果取决于组织走向、负荷形状、端部连接与加重位置。现有证据没有证明高棘龙具有独一无二、全面省能的支撑系统。','Elevated attachments can spare force. Their value depends on paths, loading, end restraint and placement of mass. A unique, generally economical support system remains unproven.')),'check',style='topic pale tight')
 links=[
 ('Stovall','孤立神经棘的原始描述，第 710 页。','Isolated spine description, p. 710.'),
 ('Currie','两件标本的股骨尺寸，表 1。','Femoral lengths of two specimens, table 1.'),
 ('Dempsey','薄厚背质量、质心与装架图。','Body volumes, centers and mount image.'),
 ('Figshare','版本 2 分段凸包，四套端点。','Version 2 hulls for four endpoints.'),
 ('Bates12','异特龙类运动解剖与杠杆。','Allosauroid locomotor leverage.'),
 ('Dryad','补充材料目录可查，文件需登录。','Metadata only. File requires login.'),
 ('Bates09','相同装架的体重与质心。','Earlier mass and center for this mount.'),
 ('Rugose','棘突粗糙突起与组织学证据区分。','Projection scores and histological evidence.'),
 ('Macaulay','留出体积分段与重新拟合。','Segment volume training and tests.'),
 ('Molnar15','幼年尼罗鳄组织移除试验。','Crocodile tissue removal series.'),
 ('Cobley','鸵鸟颈椎活动度。','Ostrich neck excursions.'),
 ('Lockwood','另一支恐龙的高棘和姿态讨论。','Tall spines and posture in other dinosaurs.')]
 src=''
 for key,zh,engl in links:
  z=refs[key]
  src+=f'<section><a href="https://doi.org/{z["doi"]}">{he(z["cite"])} ↗</a><p>'+T(zh,engl)+'</p><span>'+he(z['doi'])+'</span></section>'
 page('sources',T('资料与复核','SOURCES AND AUDIT'),T('从图版回到证据','From plate to evidence'),
 T('英文主稿列出完整引文。下列原始资料可按 DOI 查找。网页版各图下方提供输出表格，离线实验台记录对应的原表行号。','See the manuscript for all references. The HTML edition links individual output tables. The offline experiments retain original row numbers.'),
 '<div class="smallrefs">'+src+'</div>'+chunk(T('检索边界','Search boundary'),T('2026 年 12 月 18 日（北京时间）在 Europe PMC、OpenAlex 和 Crossref 运行 18 组查询，去重后 949 条记录。结果按接口上限截取，并辅以引文核查。未据此宣称优先权。','On 18 December 2026 in China, 18 bounded queries in Europe PMC, OpenAlex and Crossref yielded 949 unique metadata records. Citation checks extended this search. Priority remains unestablished.'))+
 note(T('可复核性','Verification'),T('主目录的 Reproduce.cmd 在新目录重算。敏感性扫描包括 1,887 万余次求值。CUDA 与 AVX-512 的双精度对照覆盖 524,288 个输入，七项输出一致。数值一致不等同于解剖学验证。','Reproduce.cmd recomputes in a fresh folder. The sensitivity design has 18.87 million evaluations. CUDA and AVX-512 double precision agree on seven outputs across 524,288 benchmark inputs. Numerical agreement cannot establish anatomy.'))+
 '<p class="footnote">'+T('人类提出研究问题和限制。OpenAI Codex（GPT-6）参与检索、建模、编程、分析、作图与写作。尚待独立人员审查、署名和资料入库。','A human supplied the question and constraints. OpenAI Codex (GPT-6) assisted with search, modeling, code, analysis, plotting and writing. Human review, authorship and archival deposit are pending.')+'</p>','check',style='topic tight')
 toc=''.join(f'<a href="#{k}"><i>{ids.index(k)+1:02}</i>{s}</a>'for k,s in [
  ('evidence',T('从标本到重建','Fossils and reconstruction')),('fig2',T('共享支点的原理','Why sharing matters')),
  ('fig4',T('终端与承载','Boundary and support')),('fig5',T('伸肌、棘根与抗扭','Force, stress and twist')),
  ('fig6',T('动态与步态','Motion and work')),('fig7',T('敏感性与验证','Sensitivity and tests')),
  ('next',T('结论与新测量','Interpretation')),('sources',T('来源与复核','Sources and audit'))])
 output='<!doctype html><html lang="'+language+'"><head><meta charset="utf-8"><title>TITAN · '+title+'</title><meta name="viewport" content="width=device-width,initial-scale=1"><style>'+ (ROOT/'src/reader.css').read_text(encoding='utf8')+'</style></head><body><main>'+('\n'.join(pages)).replace('INDEX_LINKS',toc)+'</main></body></html>'
 p=R/(name+'.html');p.write_text(output,encoding='utf8')
 return p,titles,ids

def render(pw,spec):
 p,titles,ids=spec
 en=p.stem.endswith('EN')
 context=pw.new_context(viewport={'width':1240,'height':1310},locale='en-US'if en else'zh-CN')
 page=context.new_page();external=[];error=[]
 page.on('request',lambda r:external.append(r.url) if r.url.startswith('http')else None)
 page.on('pageerror',lambda e:error.append(str(e)))
 page.goto(p.as_uri(),wait_until='load')
 page.evaluate('document.fonts.ready')
 page.emulate_media(media='print')
 page.evaluate("""()=>{document.body.classList.add('overlay')
  for(const a of document.querySelectorAll('.bottom a')){let text=a.href.split('#').pop();a.textContent=(document.documentElement.lang==='en'?'Offline experiment  /  ':'离线实验页　/　')+text}
 }""")
 page.evaluate('document.fonts.ready')
 rects=page.evaluate("""()=>[...document.querySelectorAll('article')].map(el=>{
  const r=el.getBoundingClientRect(),get=x=>x.getBoundingClientRect(),fig=el.querySelector('.canvas'),bot=el.querySelector('.bottom');
  let result={id:el.id,pageW:r.width,pageH:r.height,excess:el.scrollHeight-el.clientHeight}
  if(bot){result['clearance']=(get(bot).y-get(bot.previousElementSibling).bottom)*210/r.width;result['tail']=(r.bottom-get(bot).bottom)*210/r.width}
  if(fig){const t=get(fig.querySelector('img'));Object.assign(result,{key:fig.dataset.plate,left:t.x-r.x,top:t.y-r.y,w:t.width,h:t.height})}
  return result})""")
 print(p.stem,'print excess',[(i+1,round(z['tail'],2)) for i,z in enumerate(rects)if z.get('tail',13)<12.8],flush=True)
 work=ROOT/'work/tmp'/(p.stem+'-type.pdf')
 page.pdf(path=work,print_background=True,prefer_css_page_size=True,tagged=True)
 page.emulate_media(media='screen')
 page.evaluate("document.body.classList.remove('overlay')")
 page.reload(wait_until='load')
 page.set_viewport_size({'width':390,'height':844})
 page.evaluate('document.fonts.ready')
 mobile=page.evaluate("""()=>({size:[document.documentElement.clientWidth,document.documentElement.scrollWidth],badImages:[...document.images].filter(x=>!x.naturalWidth).length,links:[...document.links].filter(a=>a.getAttribute('href').startsWith('#')&&!document.getElementById(a.hash.substr(1))).length})""")
 print('mobile',mobile,'external',external,'errors',error,flush=True)
 assert mobile['size'][0]>=mobile['size'][1] and not mobile['badImages']and not mobile['links']and not external and not error
 context.close()
 doc=PdfReader(work);out=PdfWriter(clone_from=doc)
 print('type pages',len(doc.pages),flush=True)
 if len(doc.pages)!=len(rects):
  for i,k in enumerate(doc.pages):print(i,k.extract_text()[:22].replace('\n',' '))
  return None
 for i,(page,r,t)in enumerate(zip(out.pages,rects,titles)):
  out.add_outline_item(title=t,page_number=i)
  if '/Annots'in page:
   # Local disk links belong to the HTML edition. PDF keeps DOI and internal links only.
   ann=page['/Annots']
   for ix in range(len(ann)-1,-1,-1):
    a=ann[ix].get_object();link=a.get('/A',{})
    if link and str(link.get_object().get('/URI','')).startswith('file:'):ann.pop(ix)
  if 'key'not in r:continue
  item=PdfReader(FIG/('Figure'+r['key']+'_2col.pdf')).pages[0]
  u=float(page.mediabox.width)/r['pageW'];v=float(page.mediabox.height)/r['pageH']
  W=float(item.mediabox.width);H=float(item.mediabox.height)
  zoom=min(u*r['w']/W,v*r['h']/H)
  dx=u*(r['left']+r['w']/2)-zoom*W/2
  dy=float(page.mediabox.height)-v*(r['top']+r['h']/2)-zoom*H/2
  page.merge_transformed_page(item,Transformation().scale(zoom).translate(dx,dy))
  r['scale']=zoom
  page.compress_content_streams()
 out.add_metadata({'/Title':'PROJECT TITAN | '+titles[0],'/Author':'Project TITAN','/Subject':'Research draft · Illustrated mechanics of Acrocanthosaurus','/Creator':'Project TITAN, Chromium and native scientific PDF plates'})
 out.write(p.with_suffix('.pdf'))
 print('art scale',np.round([q['scale']for q in rects if 'scale'in q],3))
 save_json(HIST/(p.stem+'_reader.json'),dict(layout=rects,mobile=mobile,external=external,errors=error,pages=len(rects),bookmarks=titles))
 return len(doc.pages)
def main():
 start()
 with sync_playwright()as pw:
  cand=sorted(Path(os.environ.get('PLAYWRIGHT_BROWSERS_PATH','.')).glob('chromium_headless_shell-*/chrome-headless-shell-win64/chrome-headless-shell.exe'))
  b=pw.chromium.launch(executable_path=str(cand[-1]) if cand else None,headless=True)
  for k in [0,1]:
   if len(sys.argv)>1 and str(k)not in sys.argv:continue
   render(b,edition(k))
  b.close()
if __name__=='__main__':main()
