#! /usr/bin/env python3
# Author: Izaak Neutelings (August 2025)
# Description: Plot tau decay mode migration matrix (reco vs. gen.)
# Instructions:
#   python3 plotDMMatrices.py output/tauAlgoEffs_2024.root -v1
import os, sys
sys.path.append("python")
from math import floor, ceil
from utils import loadconfig, warning
from rocutils import addCommonROCArgs, getROCFiles
from histutils import getHistFromFile
from plotutils import setera, drawtext
from ROOT import gROOT, TCanvas, TH2F, TLine, TColor,\
                 kBlack, kRed, kCherry
gROOT.SetBatch(True) # do not open GUI windows
CONFIG = loadconfig() # settings like cuts, binning, labels, ...

# CMS STYLE
import cmsstyle as CMS
if CMS.cmsStyle is None:
  CMS.setCMSStyle()
  CMS.SetCMSPalette()
  from ROOT import gStyle # import after cmsstyle

# DM BINS
# Real tau decay modes (genmatch==5):
#   0=OneProng0PiZero, 1=OneProng1PiZero, 2=OneProng2PiZero, 10=ThreeProng0PiZero, 11=ThreeProng1PiZero,
#   15=Other, -1=No Tau-GenVisTau match
# Other genmatches (fakes):
#   -2=Unrecognized genmatch, 16=Electron, 17=Muon, 18=q/g jet


def remapDMAxis(oldhist, newhist, allow_dms, merge_dms=[3,6], axis='x', verb=0):
  """
  Create maps between bins of the old to new histogram axes
   - make the bins dense (merge some decay modes, remove invalid ones)
   - check for invalid decay modes
   - reorder
  """
  xax_old = oldhist.GetXaxis() if axis=='x' else oldhist.GetYaxis()
  xax_new = newhist.GetXaxis() if axis=='x' else newhist.GetYaxis()
  ixmap   = [(-1,-1,-1)]*(xax_old.GetNbins()+2) # incl. under- and overflow
  nxbins  = len(allow_dms)
  xmin, xmax = int(floor(xax_old.GetXmin())), int(ceil(xax_old.GetXmax()))
  if verb>=1:
    (ix_str,dm_str) = ('ix','gendm') if axis=='x' else ('iy','recodm')
    print(">>>")
    print(f">>>   {'old hist':>10}  -> {'new hist':>11}")
    print(f">>>   {ix_str:>4} {dm_str:>5}  -> {ix_str:>4} {dm_str:>6}   bin label")
    print(">>>   "+'-'*30)
  for dm_old in range(xmin,xmax):
    ix_old = xax_old.FindBin(dm_old)
    ix_new = nxbins+1 # default = overflow
    dm_new = dm_old
    if dm_old in merge_dms:
      dm_new -= 1 # merge with previous
    dm_lab = CONFIG['text']['dm'].get(dm_new,'unknown')
    if dm_new in allow_dms:
      ix_new = allow_dms.index(dm_new)+1
      xax_new.SetBinLabel(ix_new,dm_lab)
    ixmap[ix_old] = (ix_new,dm_old,dm_new)
    if verb>=1:
      print(f">>>   {ix_old:>4} {dm_old:>5}  -> {ix_new:>4} {dm_new:>6}   {dm_lab}")
  return ixmap
  

def getDMHist(infile, algo, postfix, norm='cols', zscale=1.0, verb=0):
  """Make compact DM (migration) matrix for given file and tau algorithm."""

  # get input histogram
  # x axis = generator hadronic tau decay mode (GenVisTau_dm):
  #   0=OneProng0PiZero, 1=OneProng1PiZero, 2=OneProng2PiZero,
  #   10=ThreeProng0PiZero, 11=ThreeProng1PiZero,
  #   15=Other
  # y axis = reconstructed DM (Tau_dm):
  #   -1=No Tau-GenVisTau match
  #   0=OneProng0PiZero, 1=OneProng1PiZero, 2=OneProng2PiZero,
  #   10=ThreeProng0PiZero, 11=ThreeProng1PiZero,
  hname_old = f"dm/{algo}/dm{algo}_gendm_{postfix}"
  hname_new = f"dm_matrix_{algo}_{postfix}"
  oldhist   = getHistFromFile(hname_old,infile)
  
  # create maps between bins of the old to new histogram axes
  # - make the bins dense (merge some decay modes, remove invalid ones)
  # - check for invalid decay modes
  # - reorder, putting 5-6 and -1 last
  gendms_new  = [ 0, 1, 2, 10, 11, 15 ]
  recodms_new = [ 0, 1, 2, 10, 11, 5, -1 ]
  merge_dms   = [ 3, 6 ]
  nxbins  = len(gendms_new)
  nybins  = len(recodms_new)
  newhist = TH2F(hname_new,hname_new,nxbins,0,nxbins,nybins,0,nybins)
  newhist.SetDirectory(0)
  ixmap = remapDMAxis(oldhist, newhist, gendms_new,  merge_dms=merge_dms, axis='x', verb=verb)
  iymap = remapDMAxis(oldhist, newhist, recodms_new, merge_dms=merge_dms, axis='y', verb=verb)
  
  # reorder DMs and compactify
  if verb>=1:
    print(">>>")
    print(f">>> {'old dms':^14}|{'new dms':^14}|{'old hist':^19}|{'new hist':^19}")
    print(f">>> {'gen':>6} {'reco':>6} |{'gen':>6} {'reco':>6} |{'ix':>4} {'iy':>4} {'ntaus':>8} |{'ix':>4} {'iy':>4} {'ntaus':>8}")
    print(">>>  "+'-'*70)
  for ix_old in range(1,len(ixmap)):
    ix_new, gendm_old, gendm_new = ixmap[ix_old]
    for iy_old in range(1,len(iymap)):
      iy_new, recodm_old, recodm_new = iymap[iy_old]
      zval_old = oldhist.GetBinContent(ix_old,iy_old)
      if zval_old>0 and (ix_new>nxbins or iy_new>nybins): # overflow
        warning(f"Found {zval_old} taus in illegal {gendm_old=} and {recodm_old=}! Ignoring...",pre="getDMHist")
        continue
      if zval_old==0 and verb<=3:
        continue
      zval_new = zval_old + newhist.GetBinContent(ix_new,iy_new)
      if verb>=1:
        print(f">>> {gendm_old:6d} {recodm_old:6d} |{gendm_new:6d} {recodm_new:6d} |"
              f"{ix_old:4d} {iy_old:4d} {zval_old:8g} |{ix_new:4d} {iy_new:4d} {zval_new:8g}")
      newhist.SetBinContent(ix_new,iy_new,zval_new)
  
  # normalize cells
  if norm=='cols': # normalize columns
    for ix in range(1,nxbins+1):
      ntot = sum(newhist.GetBinContent(ix,iy) for iy in range(nybins+1))
      if ntot<=0:
        continue
      for iy in range(1,nybins+1):
        zval = newhist.GetBinContent(ix,iy)
        newhist.SetBinContent(ix,iy,zscale*zval/ntot)
  elif norm=='rows': # normalize rows
    for iy in range(1,nybins+1):
      ntot = sum(newhist.GetBinContent(ix,iy) for ix in range(nxbins+1))
      if ntot<=0:
        continue
      for ix in range(1,nxbins+1):
        zval = newhist.GetBinContent(ix,iy)
        newhist.SetBinContent(ix,iy,zscale*zval/ntot)
  else:
    raise IOError(f"Did not recognize {norm=!r}")
  
  return newhist
  

def plotDMMatrix(hist, tag="", outdir='plots', **kwargs):
  """Plot DM migration matrix."""
  xtitle = CONFIG['title'].get('gendm', "Generated decay mode")
  ytitle = CONFIG['title'].get('dm',    "Reconstructed decay mode")
  algo   = kwargs.get('algo',None)
  if algo and algo in CONFIG['text'].get('regressAlgo',[]):
    recoalgo = CONFIG['text']['regressAlgo'][algo]
    ytitle += f" with {recoalgo}"
    ###if recoalgo=='HPS':
    ###  ytitle = f"Decay mode reconstructed by {recoalgo}"
    ###else:
    ###  ytitle = f"Decay mode regressed by {recoalgo}"
  cname  = 'canvas'
  xtitle = kwargs.pop('xtitle', xtitle          )
  ytitle = kwargs.pop('ytitle', ytitle          )
  ztitle = kwargs.pop('ztitle', hist.GetTitle() )
  showz  = kwargs.pop('showz',  False           )
  logz   = kwargs.pop('logz',   False           )
  exts   = kwargs.pop('ext',    ['.png','.pdf'] )
  zmax   = kwargs.pop('zmax',   1.0             )
  text   = kwargs.pop('text',   None            )
  grid   = kwargs.pop('grid',   'xy'            )
  grid   = kwargs.pop('grid',   'xy'            )
  xmin, xmax = hist.GetXaxis().GetXmin(), int(hist.GetXaxis().GetXmax())
  ymin, ymax = hist.GetXaxis().GetXmin(), int(hist.GetYaxis().GetXmax())
  lwidth = 3 # frame line width
  
  # SET CANVAS
  lmarg, rmarg = 0.35, 0.05
  bmarg, tmarg = 0.16, 0.06
  cw, ch = 900, 800 # canvas width, height
  canvas = TCanvas(cname,cname,cw,ch)
  canvas.SetMargin(lmarg,rmarg,bmarg,tmarg) # LRBT
  canvas.SetTicks(1,1)
  canvas.SetLogz(logz)
  canvas.SetGrid('x' in grid,'y' in grid)
  canvas.SetFrameLineWidth(lwidth)
  
  # SET AXES
  tsize = 0.052
  lsize = 0.056
  objects = [ ] # to prevent python's garbage collection
  hist.GetXaxis().SetLabelOffset(0.0070)
  hist.GetYaxis().SetLabelOffset(0.0040)
  hist.GetZaxis().SetLabelOffset(-0.004 if logz else 0.004)
  hist.GetXaxis().SetLabelSize(lsize)
  hist.GetYaxis().SetLabelSize(lsize)
  hist.GetXaxis().SetTitleSize(tsize)
  hist.GetYaxis().SetTitleSize(tsize)
  hist.GetZaxis().SetTitleSize(tsize)
  hist.GetXaxis().SetTitleOffset(1.48)
  hist.GetYaxis().SetTitleOffset(2.35)
  hist.GetZaxis().SetTitleOffset(0.80 if logz else 0.76)
  hist.GetXaxis().SetNdivisions(6)
  hist.GetYaxis().SetNdivisions(6)
  hist.GetXaxis().SetTickLength(0.06)
  hist.GetXaxis().SetTitle(xtitle)
  hist.GetYaxis().SetTitle(ytitle)
  hist.GetZaxis().SetTitle(ztitle)
  if zmax is not None:
    hist.SetMaximum(zmax)
  
  # COLORS
  mstyle = 42 # normal=42, bold=64
  gStyle.SetPalette(kCherry)
  TColor.InvertPalette()
  gStyle.SetPaintTextFormat(".2f") # for marker text
  gStyle.SetTextFont(mstyle)
  hist.SetMarkerColor(kBlack)
  hist.SetMarkerSize(38*tsize)
  
  # DRAW
  #print(frame.SetBins(xmax,0,xmax,ymax,0,ymax))
  #print(xmax,ymax,frame.GetXaxis().GetNbins(),frame.GetYaxis().GetNbins())
  dopt = 'COLZ TEXT' if showz else 'COL TEXT'
  hist.Draw(dopt)
  
  # LABELS
  if text:
    latex = drawtext(text,x=0.04*lmarg,y=0.75*bmarg,
                     tsize=0.5*lsize,align=13,inside=False)
    objects.append(latex)
  
  # SUBDIVISIONS
  xlines = [5]
  ylines = [5]
  for x in xlines:
    line = TLine(x,ymin,x,ymax)
    line.SetLineWidth(lwidth)
    line.SetLineColor(kBlack)
    line.Draw('SAME')
    objects.append(line)
  for y in ylines:
    line = TLine(xmin,y,xmax,y)
    line.SetLineWidth(lwidth)
    line.SetLineColor(kBlack)
    line.Draw('SAME')
    objects.append(line)
  
  # WRITE
  CMS.CMS_lumi(canvas,0)
  #CMS.UpdatePad(canvas)
  canvas.RedrawAxis('F') # force frame
  canvas.RedrawAxis('G') # force grid
  pname = os.path.join(outdir,f"dm_matrix{tag}")
  for ext in exts:
    canvas.SaveAs(pname+ext)
  canvas.Close()
  

def main(args):
  
  # GLOBAL SETTINGS from config.yaml
  tauAlgos   = CONFIG['tauAlgos']
  postfixes  = CONFIG['dm']['postfixes']
  dmWPs      = CONFIG['dm']['wps']
  genmatches = CONFIG['genmatches']
  text_dict  = CONFIG['text'].get('selection',{ })
  
  # USER SETTINGS
  verbosity = args.verbosity
  infnames  = args.inputFile
  outdir    = args.outdir
  tag       = args.tag
  era       = args.era
  exts      = ['.png','.pdf']
  if outdir:
    os.makedirs(outdir,exist_ok=True)
  
  # INPUT
  infile0, infiles = getROCFiles(infnames,tag=tag,genmatches=genmatches)
  
  # ERA/LUMI TEXT
  era, etag = setera(era,infnames[0])
  
  # MATRICES
  wp = None
  for algo in tauAlgos:
    for postfix in postfixes[algo]:
      postfix_ = postfix
      ptag     = f"_{algo}{etag}_{postfix}{tag}"
      dmhist   = getDMHist(infile0,algo,postfix_,verb=verbosity)
      texts    = text_dict.get('all_gen',[ ])+text_dict.get('all',[ ])
      plotDMMatrix(dmhist, tag=ptag, text=texts,
                   outdir=outdir, ext=exts, verb=verbosity)
  
  # CLOSE
  infile0.Close()
  for infile in infiles.values():
    infile.Close()
  

if __name__ == '__main__':
  from argparse import ArgumentParser
  description = """This script make tau decay mode migration matrices."""
  parser = ArgumentParser(description=description,epilog="Good luck!")
  addCommonROCArgs(parser, outdir='plots/dms')
  args = parser.parse_args()
  main(args)
  print(">>> Done!")
  
