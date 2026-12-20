"""Exploratory sensitivity (post E4). No calibration to the targeted ratio."""
from support3d import *
def variants():
 w=windows().query('include==1')
 for n,shift,root,angle in [(28,0.,0.,0.),(16,.35,0.,0.),(16,0.,.10,0.),(16,0.,-.10,0.),(16,0.,0.,.1745329252),(16,0.,0.,-.1745329252)]:
  for t in w.index:yield (t,n,shift,root,angle)
if __name__=='__main__':
 a=run(list(variants()),'M3_controls')
 print(a.groupby(['n','shift','root','angle','m3']).paired.median())

