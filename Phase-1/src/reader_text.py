"""Parallel editorial texts for the illustrated reports.
Plate identifiers resolve to the numerical publication artwork.
"""
plates={}
def add(k,section,page,source,zh,en):
 plates[str(k)]=dict(section=section,page=page,sources=source.split(),texts=[zh,en])
add(1,('整身体积','BODY ENVELOPES'),'support','source_reconstruction volume_audit guide_nodes mass_scenarios',(
'先给高背称重',
'薄和厚两种外形都来自已发表的体积重建。它们相差约 1.16 吨。把组织放在哪里，也会改变身体转动的难易。',
'读图　A、B 的空心点是髋部原点，实心点是质心。C 的灰褐色带为两条轮廓之间的可用高度。D 画出了受力线到转动中心的垂距。',
'质心后移，弯矩仍会增加',
'从低背到厚背，质心向髋部靠近约 12 厘米，绕质心的俯仰惯量增加 21%，滚转惯量增加 44%。最靠近骨盆的切面只计前方的重量，重力矩从 43.5 增至 49.1 kN·m。',
'低背如何得到',
'从薄型中移除独立的高背层，包括它在尾部的部分，得到 6.914 吨的人工对照。它没有对应的新化石。模型沿背和颈设 22 个支点，相邻支点之间有 21 个活动间隙。'),(
'Weighing the ridge',
'Two published reconstructions of the same mount differ by 1.16 tonnes. Where the added tissue sits matters as much as how much there is.',
'A and B mark the hip with an open circle and the mass center with a solid one. C traces the available heights. D shows the perpendicular distance from a joint to the line of pull.',
'A closer center, a larger moment',
'From low to thick, the mass center moves about 12 cm closer to the hip. Central pitch inertia rises by 21% and roll inertia by 44%. The first cut bears the weight ahead of it. That moment rises from 43.5 to 49.1 kN m.',
'Constructing a low body',
'Removing the separate ridge, including its tail component, from the thin reconstruction leaves 6.914 t. This is a designed comparator. The model places 22 mechanical stations along the trunk and neck with 21 mobile gaps.'))
add(2,('被动支撑','PASSIVE SUPPORT'),'bend','modal_network rod_patterns sharing_threshold budget_sections',(
'一根棘突，两边的拉力',
'把相邻两节的拉力画在同一根支柱上，就能看出背部为何有时变硬，有时却更容易弯。',
'读图　A、B 比较两种外加转角。C 的横轴是空间模式的序号，从平缓到逐节交替。纵轴大于 1 表示高位更硬。D 改变相邻连接通过支点互相影响的程度。',
'同向弯曲',
'相邻连接的拉力增量接近，支点两侧受力可部分抵消。13 个间隙一起平缓弯曲时，三维弹性支柱模型的高低位刚度比为 3.74。加入预拉伸、允许支柱有限转动后为 3.735。',
'逐节交替',
'相邻关节的转动方向交替时，支点两侧拉力的变化可以共同推动支点弯曲。第 4 种模式开始低于 1，最后降至 0.322。这些模式是指定的试验动作，并非动物的振动频率。'),(
'One support, two pulls',
'Draw the pulls on opposite sides of a single spine. The difference between them helps explain how raising a chain of attachments can make it more compliant.',
'A and B prescribe two bends. In C, pattern number orders spatial variation from smooth to alternating. Above one, the high path is stiffer. D changes how strongly adjacent links interact through a post.',
'Turning together',
'Similar tension increments on either side partly cancel at an interior post. In the 13-gap elastic solid model the high-to-low stiffness ratio for the broadest bend is 3.74. With preloaded links on finite-rotation rods it is 3.735.',
'Alternating turns',
'When neighbors turn opposite ways, their changes in pull can bend the post in the same direction. The ratio first falls below one at pattern 4 and reaches 0.322 at pattern 13. These are prescribed shapes, with no assigned frequency.'))
add(3,('附着位置','ATTACHMENT GEOMETRY'),'face','face_patterns alignment_crossings face_independent',(
'相差几厘米，答案就会变',
'软组织究竟附着在神经棘哪一面、哪一段，化石没有给出完整坐标。我们把这一缺口直接放进试验。',
'读图　每条连接止于相向侧面上的一个附着区。C 按自由高度的比例下移一侧，D 对两种支柱下移同样的毫米数。图中负方向表示向尾一面的附着区下移。',
'按比例移动',
'两端齐平时，首末两种模式的刚度比分别为 2.963 和 0.272。向尾一面下移自由高度的 8.62%，平缓弯曲的收益归零。向头一面对应的临界值为 17.47%。',
'按相同距离移动',
'两种高度都下移相同距离，试到 65 毫米仍有平缓弯曲的收益。8.62% 因此不能用作化石上的诊断线。需要实测的是相邻附着区的高度关系、跨度和方向。'),(
'Which face carries the load?',
'The fossils leave the positions and extent of the attachments open. Shifting one end of every link turns that uncertainty into a mechanical test.',
'The links now terminate on facing surfaces. C lowers one patch by a fraction of free post height. D applies the same distance on both routes. Negative positions refer to lowering the tail-facing patch.',
'An offset measured in fractions',
'Aligned faces give first and last ratios of 2.963 and 0.272. Lowering the caudal patch by 8.62% of free height erases the smooth advantage. The corresponding threshold on the cranial side is 17.47%.',
'An offset measured in millimeters',
'The benefit survives equal offsets through 65 mm in either direction. The fractional threshold cannot diagnose an attachment on a fossil. Adjacent patch positions, the span between them and their inclination would all matter.'))
add(4,('终端与载荷','BOUNDARY CONDITIONS'),'pelvis','mount_sections controlled edge_shares bridge incremental_roots',(
'骨盆端改变了判断',
'先规定背要弯成什么形状，再让一组力矩自行决定各节弯多少。这两种问法在同一段背上给出了不同的结果。',
'读图　A 按装架侧视图拟合十根支柱，紫色为假设接回的一根。B 为指定转角。C、D 为施加力矩。E、F 用各模型自身的质量，对比增加 0.01 g 时的应变能与局部转角。',
'少一段就会换号',
'九间隙的首模式刚度比为 1.232。施加低背重力矩形状的相同增量，刚度比降为 0.815。高位顺应性有 64% 来自靠骨盆的末端。把两种模型的这一端都加硬至约 1.52 倍，即可打平。',
'接回骨盆侧',
'新增活动间隙也受载时，刚度比为 1.098。在 7.32 吨处，等截面下的应变能比为 0.974，等体积下为 1.015。前一种情况下，峰值转角仍是低位的 2.12 倍。'),(
'The missing end of the row',
'First prescribe a shape. Then apply a set of moments and allow the joints to choose how much to rotate. The same back gives two different answers.',
'A fits ten supports to a mount and adds a hypothetical pelvic one in purple. B prescribes angles. C and D prescribe moments. E and F compare strain energy and rotations during a small acceleration increment of 0.01 g.',
'Where the load enters',
'The nine-gap row gives 1.232 for the first bend. Under a common gravity-shaped moment, effective stiffness falls to 0.815. One caudal post supplies 64% of high-path compliance. Stiffen that post in both bodies about 1.52-fold and the two tie.',
'Restoring a mobile gap',
'Loading the additional gap raises the ratio to 1.098. At 7.32 t the strain energy ratio is 0.974 at equal area and 1.015 at equal volume. In the first case the largest local rotation is still 2.12 times the low value.'))
add('S1',('静态承载','STATIC CAPACITY'),'pre','restlength_uniform restlength_inverse restlength_independent',(
'更硬的背能托住多少重量',
'刚度衡量再加一点力会变形多少。站立支撑还取决于原来拉得有多紧。这里把连接的自由长度缩短 3%，让支点先弯到平衡。',
'读图　A 中空心圈来自独立四面体求解。B 逐间隙比较抵消的重力矩比例。C 要求每个间隙恰好分担同一比例。D 把可用截面限制到相同或各自的附着面积。',
'相对更硬，实际分担较少',
'接回骨盆后，高低位刚度比为 1.063。两者在最弱一节各分担 9.96% 和 9.50%。把截面都限至 947 mm²，刚度比升至 1.614，分担反而降至 3.29% 和 2.88%。',
'一项预测失败',
'若要求各节按相同比例分担，高位有三处需要起始松弛。允许这种松弛后，按原刚度从零载荷逐渐增加，3% 自由缩短上限下，高位先在 3.27% 触及限制，低位为 8.12%。'),(
'How much weight can it carry?',
'Stiffness describes the response to the next increment of force. Supporting a standing body also depends on tension already present. Shorten the links by 3% and let the supports settle.',
'A checks the tangent with independent tetrahedra. B gives the fraction of local gravity moment resisted. C requires identical fractions everywhere. D limits areas using the smallest common footprint or local footprints.',
'Stiffness and assistance diverge',
'With the pelvic link, the stiffness ratio is 1.063. Minimum support fractions are 9.96% high and 9.50% low. Capping both areas at 947 mm² raises the ratio to 1.614 while reducing those fractions to 3.29% and 2.88%.',
'A failed prediction',
'Proportional support requires initial slack at three high gaps. Allow it, restore the original rigidity and increase loading from zero. The first 3% shortening limit arrives at just 3.27% support high versus 8.12% low.'))
add(5,('主动伸肌','ACTIVE EXTENSORS'),'support','active_equilibrium angle_thresholds space_budget allocation',(
'少用一半力，代价在哪里',
'用同样重的两种厚背做对照。只加质量会增加支撑需求，肌肉用到多出来的高度，力臂才会变长。',
'读图　A 比较站立与口端受力。B 允许支点变形。C 让运动幅度决定所需的肌纤维长度。D 把每段空间全填上水平肌纤维，估算局部可产生的最大力矩。',
'从站立到撕扯',
'允许支柱弯曲后，站立伸肌峰值从 205.6 降至 100.0 kN。加上口端向前 3 kN、向下 4 kN 的外力，峰值为 271.7 和 128.9 kN。载荷用来试探抗拉能力，不能解释为实测咬力。',
'更长的力臂也要求更多行程',
'纤维在同样转角下需要缩短更多。以本研究的材料和路径假设，肌量优势在站立 5.28°、牵拉 6.16° 附近消失。允许跨越多个关节可改变局部空间是否够用。'),(
'Half the force, at what cost?',
'Give two thick backs identical mass. Adding that mass increases demand. The moment arm grows only when the simulated muscles use some of the extra height.',
'A compares standing with muzzle loading. B permits post flexure. C lets angular excursion determine fiber length. D fills the local space with horizontal fibers to estimate the available moment.',
'Standing and pulling',
'With support flexure, the standing peak falls from 205.6 to 100.0 kN. Adding a 3 kN forward and 4 kN downward muzzle force raises the peaks to 271.7 and 128.9 kN. This is a resistance test. No bite force was measured.',
'Reach costs excursion',
'At the same angular change the higher path must shorten farther. The modeled muscle mass advantage disappears near 5.28° in standing and 6.16° under pull. Muscle paths spanning several joints change the local space constraint.'))

add('S3',('结构安全','SECTION DEMAND'),'support','solid_h27 solid_tet10 active_guides width_needed',(
'支点自身也会弯',
'即使肌肉拉力减小，局部的棘根弯矩仍可能增加。局部支点承受两侧连接传入的合力，棘根弯矩还与受力高度有关。',
'读图　A 为 0.57 米高试件，在顶端施加合力 1 N，色带表示中面纵向正应力。B 比较两种截面和两种有限元。C 为另一项站立计算的截面应力筛查。空心点已假定端部五路分担。',
'内部棘根弯矩几乎加倍',
'在允许支点弯曲的站立试验中，内部峰值弯矩从 2.55 增至 5.07 kN·m。对应截面筛查由 79 升至 159 MPa。把结果放回原来的尺度，还需要知道棘根内部的材料分布。',
'不能据此诊断骨折',
'100 MPa 是试验中的比较线，两种构型的端部都超过它。横宽、皮质厚度、气腔、棘根到椎弓的受力传递和端部实际分担都没有逐项测得。该图指出最需要扫描的位置。'),(
'The supports themselves bend',
'A smaller muscle pull can go with a larger bending moment at the base. The resultant of two attachments and the height at which it acts both matter.',
'A shows midplane normal stress on 0.57 m test solids loaded by 1 N. B compares two sections and two finite elements. C uses a separate standing section screen. Open markers include fivefold load sharing.',
'Interior bending almost doubles',
'In the flexible standing comparison the largest interior root moment rises from 2.55 to 5.07 kN m. The associated screen rises from 79 to 159 MPa. Interpreting that number requires the material distribution within each root.',
'An anatomical target for scanning',
'The 100 MPa line is a trial threshold. Both models exceed it at an end. Width, cortical thickness, pneumatic spaces, arch load transfer and real end sharing remain unresolved. These calculations cannot diagnose a fracture.'))
add('S2',('抗扭','TWIST'),'tors','bilateral_tangent bilateral_independent bilateral_locations',(
'交叉连接能抗扭，增高却未必',
'原始描述记载，孤立神经棘前后两面中间有粗糙的骨板，两旁有沟。由此可以提出双侧附着试验，但无法确定组织的真实走向。',
'读图　A 俯视相邻两根棘突。绿色短线表示狭窄附着区。B 绕身体长轴施加力偶，允许另两个方向转动。C 改变关节本身的刚度。D 横向移动附着区。',
'被推翻的方向预测',
'九间隙模型中，交叉连接比同侧连接更抗扭。保持交叉并抬高路径，端部抗扭刚度却从 74.97 降至 74.24 kN·m/rad。两种独立求解的高低位比为 0.99026 和 0.99014。',
'结论会随关节假设移动',
'把背景关节刚度降为十分之一，比值又升至 1.034。两条受拉路径只能对三个转动方向给出至多两个独立约束。交叉线可彼此穿过是理想化条件，组织层次仍待查。'),(
'Crossing helps. Does height?',
'A rough median plate flanked by grooves appears in the original account of an isolated spine. It motivates a bilateral test while leaving the actual paths unknown.',
'A looks down on paired attachments, with patches in green. B applies a long-axis couple with the other rotations free. C changes background joint stiffness. D moves the patches toward the midline.',
'A directional prediction fails',
'Crossed links resist more twist than same-side links on the nine-gap fit. Elevating the crossed path then lowers end stiffness from 74.97 to 74.24 kN m/rad. Independent solvers give high-to-low ratios of 0.99026 and 0.99014.',
'Dependence on joint support',
'Reduce the assumed background tenfold and the ratio rises to 1.034. Two axial links can add at most two independent constraints to three rotations. Crossing in this idealization allows lines to pass through one another.'))
add(6,('动态响应','MOTION AND WORK'),'walk','dynamic_response head_trace work_resolved work_resolved_summary',(
'背部省下的功，腿又花了多少',
'同一跨步中，高位被动连接可以减轻背部的主动做功。让后肢同时负担增加的质量，总正功又会发生变化。',
'读图　A、B 对应固定骨盆的小扰动试验。C、D 对应整身步态。散点为成对动作，非独立动物。正值表示高位方案多做功。不同配重方式的可行动作数并不相同。',
'短时冲击',
'口端受到持续 0.10 秒的半正弦力。竖向峰值位移从 30.3 减到 24.2 毫米，侧向只从 20.2 减到 20.0 毫米。一阶频率反而略降。固定骨盆的结果不能说明动物绊倒后会如何恢复。',
'相同动作下的账目',
'64 组中有 47 组两种构型都能维持足底接触。高位背部少做 0.032–0.538 kJ，后肢多做 1.356–1.962 kJ。每个跨步总正功的差值中位数为 +1.319 kJ。'),(
'Work saved along the back',
'An elevated passive path can reduce active work along the spine. The hindlimbs also carry the additional mass. A whole stride includes both contributions.',
'A and B hold the pelvis fixed. C and D follow the moving whole body. Each point is a motion pair. Positive values favor the low route. Different mass rules admit different numbers of paired motions.',
'A brief perturbation',
'Under a 0.10 s muzzle pulse, vertical displacement falls from 30.3 to 24.2 mm. Lateral motion changes only from 20.2 to 20.0 mm. The first frequency falls slightly. A fixed pelvis tells us little about recovery from a stumble.',
'Counting the work',
'Of 64 motion pairs, 47 meet contact conditions in both bodies. Axial savings are 0.032–0.538 kJ while the limbs expend 1.356–1.962 kJ more. The median paired increase in total positive work is 1.319 kJ per stride.'))
add('S4',('反事实检验','COUNTERFACTUALS'),'walk','force_mixtures force_mixture_range force_mixture_lp',(
'如果换一种落脚受力方式',
'知道全身运动，也不能唯一确定双脚怎样分担地面反力。我们让每个采样时刻的接触力在五套可行方案之间自由组合。',
'读图　A 先换身体质量分布，再换附着路径。B 的阴影包含任意共同混合。C 灰带允许两种复原各自选分力，绿线比较双方各自最小值。D 显示一组动作的后肢功率差。',
'沿用同一套分配权重',
'47 组动作中最小增量为 260 J。独立不等式给出的保守下界为 259 J。两种构型各自选择最省功的权重时，最小差值约 651 J。这些范围只覆盖给定的接触力组合。',
'可换号的条件',
'两边任意用不同权重，结果可正可负。只换路径而严格保持身体质量和惯量时，正功下降。走多快、迈多大、肌肉如何共同收缩都没有自由优化，也没有估计代谢消耗。'),(
'What if the feet share differently?',
'Whole-body motion does not uniquely determine how the feet share force. At each sample we allowed any convex mix of five admissible contact solutions.',
'A changes the body and then its path. B bounds common mixtures. C permits different mixtures, with the difference of separate minima in green. D shows the limb power difference for one motion.',
'Matched sharing rules',
'Across 47 pairs the smallest increase is 260 J, with an independent lower bound of 259 J. When both sides minimize work separately, the smallest difference is about 651 J. These statements cover the specified family of mixtures.',
'Where the sign can change',
'Unmatched choices admit either sign. Exchanging only the path while holding all masses and inertias fixed reduces work. Speed, stride length and recruitment were prescribed or left unresolved. Metabolic cost remains unknown.'))
add(7,('全局敏感性','GLOBAL SENSITIVITY'),'support','design_events sobol host_transfer network_ranges',(
'优势有多普遍',
'改变 16 项静力假设，八次独立扰乱低差异序列。共计算 18,874,368 次，其中 1,048,576 个基础组合用于计数。',
'读图　A 展示部分基础组合。B 颜色代表总效应指数。C 是另一个包含 405 组参数的弹性试验。D 将按躯干长度缩放的增高量移植给两种对照恐龙。',
'力下降，肌量却增加',
'在设定范围内，96.0% 的基础组合降低峰值伸肌力，79.8% 降低等效肌量。17.2% 两者方向相反。主导峰值力比的是利用高度的比例，主导肌量比的是角行程。',
'异特龙与霸王龙',
'梁模型的首末刚度比在高棘龙为 3.73 与 0.32，异特龙为 3.73 与 0.34，霸王龙为 3.01 与 0.30。该机制能在其他体形再现。试验没有把人为增高当成对照动物的真实背部。'),(
'How general is the advantage?',
'We varied 16 static assumptions in eight scrambled designs. The 18,874,368 evaluations include 1,048,576 base cases used to count design outcomes.',
'A shows a subset. B displays total sensitivity indices. C is a separate grid of 405 elastic designs. D transfers the height increment to other bodies after scaling by trunk length.',
'Lower force, more muscle',
'Peak force falls in 96.0% of base cases and equivalent muscle mass in 79.8%. Force falls while muscle mass rises in 17.2%. Height use dominates the force ratio. Angular excursion dominates the muscle mass ratio.',
'Two comparison animals',
'The first and last beam ratios are 3.73 and 0.32 in Acrocanthosaurus, 3.73 and 0.34 in Allosaurus and 3.01 and 0.30 in Tyrannosaurus. These transfers impose the height change. They establish no such anatomy in the two controls.'))
add(8,('外部检验','EXTERNAL CHALLENGES'),'check','B1_individual B2_declines B3_comparison B4_contrasts',(
'现生动物给出了保留意见',
'现生近缘类群能帮助检验某些局部作用。鳄鱼与鸵鸟提供的是不同证据，任何一项都不能直接量出高棘龙的背部刚度。',
'读图　A 为留出动物的体积分段，B 是同一装架的早期重建，C 比较鳄鱼弯曲曲线斜率，D 比较鸵鸟颈椎活动范围。连续移除组织时，已经移除的部分不会恢复。',
'鳄鱼的结果在边界上',
'两具幼年尼罗鳄标本最后移除背侧肌肉后，向腹侧弯曲的平均斜率下降 10.30%。图上读数扰动给出 8.95%–11.64%，跨过事先写下的 10% 门槛。不能称为稳健通过。',
'鸵鸟没有通过频次预测',
'移除弹性韧带后，平均腹屈行程增加 3.78°，背伸增加 0.69°。仅 7/12 个配对关节的腹屈增加超过 0.5°，未达到超过三分之二的预测。最后一步样本从两条颈减少为一条。'),(
'Living animals set limits',
'An experiment on a living lineage can test part of the argument. The crocodile and ostrich comparisons measure different outcomes. Neither supplies the stiffness of this dinosaur.',
'A checks withheld volumes. B reuses a mount through another reconstruction. C measures bending slopes in crocodiles. D tracks ostrich neck excursion. Each removal follows earlier dissections.',
'At the decision boundary',
'Removing epaxial muscles last reduces mean ventral bending slope by 10.30% in two juvenile Nile crocodiles. Reading uncertainty spans 8.95–11.64%, crossing the preset 10% boundary. The central result is fragile.',
'A frequency prediction fails',
'Removing the elastic ligament adds 3.78° of mean ventral excursion and 0.69° dorsally. Only 7 of 12 paired joints gain over 0.5° ventrally, below the predicted share above two thirds. Two necks contribute before removal and one after.'))

add('S5',('收支平衡','WORK PARITY'),'mass','work_parity work_distribution work_parity_audit',(
'能抵消多少附加质量？',
'先让两种路径共用低背的身体，再逐渐把质量和惯量加回高位路径。两者一个步态周期的正功相等时，增重达到这条路径能抵消的上限。',
'A 为交替弯曲的一例。B 竖线为共同受力混合下可达到的范围。C 把两种分布都加重 289.7 千克。D 检查最有利的一例。',
'中位数约为 39 千克',
'沿韧带构型的增重分布，基准规则下 47 对的平衡点为 9.9–173.9 千克。每次按新体重重算双脚分担后，平衡点最多移动 0.11 千克。它只衡量模型里的关节正功。',
'仅有的反例有多脆弱',
'一组交替弯曲可在最有利的分担下省约 5 J。要求其中至少 2% 采用基准分担，节省就消失。按薄帆层本身的分布增加同样质量，所有共同混合下每周期都至少多做 172 J。'
),(
'How much extra mass can the path carry?',
'Start with both routes on the low body. Add mass and inertia to the high route until both require the same positive joint work per stride. That crossing gives a mass budget for one motion.',
'A shows one alternating bend. B gives attainable ranges over common mixtures. C adds 289.7 kg with two distributions. D tests the closest result.',
'A median of 39 kg',
'Toward the passive body, the 47 reference crossings range from 9.9 to 173.9 kg. Reallocating contact at each new mass moves them by less than 0.11 kg. This budget applies to positive work alone.',
'A fragile exception',
'One alternating motion saves about 5 J with favorable load sharing. Retaining 2% of the reference allocation removes the saving. With the thin layer’s own distribution, every common mixture adds at least 172 J per stride.'
))
add('S6',('动作选择','MOVEMENT CHOICE'),'choice','movement_best movement_choice movement_margin',(
'如果它可以自己选步态',
'把跨步长度固定在 2.706 米，在三个速度下各试 4,096 组动作。两套候选动作分别计算，也合并计算。允许两种身体各自从能站稳的候选动作中选出正功最小的一组。',
'A 中菱形为共同通过的动作数。B 给出共同动作的正功差范围与中位数。C 比较两个最小值。D 调整一组候选动作的落脚位置。',
'相同动作下的代价',
'要求压力中心离足底边界至少 5 毫米。基准分力下，共同通过的 2,348 对动作中，高位构型全部多做正功。它在低速下有更多可行动作，但最低做功仍未低于低背。',
'仅差 0.03 毫米',
'在 B 组动作和渐进换脚下，高位一度少做 451 J。低背离余量门槛仅差约 0.03 毫米。增加一组落脚前移 0.1 毫米的动作，低背即可选用，结果翻转。这里的微小距离反映筛选敏感性。'
),(
'What if each body chooses its motion?',
'With stride length fixed at 2.706 m, try 4096 candidates at each of three speeds. Each body selects its least costly eligible movement. Compare two sets of candidates and their union.',
'A counts eligible motions. B shows ranges and medians for matching motions. C compares separate minima. D adds a slight change of foot placement.',
'Matching movements',
'The center of pressure must stay at least 5 mm inside the contact boundary. All 2348 paired changes cost more with the high system under the reference allocation. Its greater choice at low speed did not reverse the minima.',
'A 0.03 mm shortfall',
'In set B with gradual transfer the high system can save 451 J. The low body misses the margin by about 0.03 mm. Adding a candidate with a 0.1 mm foot advance admits the low body and reverses the ranking. This tests a decision threshold.'
))