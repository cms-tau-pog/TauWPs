#! /usr/bin/env python3
# Author: Izaak Neutelings (August 2025)
# Instructions:
#   python3 computeTauIDWPs.py output/tauAlgoEffs_2024_Hto2Tau.root -t _Hto2Tau -v1
#   python3 computeTauIDWPs.py output/tauAlgoEffs_2024_Hto2Tau.root fake=output/tauAlgoEffs_2024_DY.root -t _Hto2Tau-DY -v1
import os, sys
import yaml # type: ignore
from datetime import datetime
from math import sqrt, exp, log10
sys.path.append("python")
from utils import warning, loadconfig
from rocutils import addCommonROCArgs, getROCFiles
from histutils import getHistFromFile
from plotutils import setera
from ROOT import TGraphErrors
import cmsstyle as CMS
CONFIG = loadconfig() # settings like cuts, binning, labels, ...


def computeEff(h_raw,den=None,incl_uf=False,verb=0):
  """
  Iterator to compute tau ID efficiencies. Scan raw output score from 0 to 1.
  If incl_uf=True, the denominator (ntot) will include the underflow.
  """
  nxbins = h_raw.GetXaxis().GetNbins()
  imin   = 0 if incl_uf else 1 # include underflow
  ntot   = h_raw.Integral(imin,nxbins+1) # include overflow
  uflow  = h_raw.GetBinContent(0)
  oflow  = h_raw.GetBinContent(nxbins+1)
  xmin, xmax = h_raw.GetXaxis().GetXmin(), h_raw.GetXaxis().GetXmax()
  scanfromzero = ('qConf' in h_raw.GetName() and xmin<0 and xmax>0)
  
  # SANITY CHECKS
  if den is None: # denominator
    den = ntot
  if uflow!=0 or oflow!=0:
    if verb>=0:
      warning(f"{h_raw.GetName()!r} has nonzero under-/overflow: "
              f"underflow={uflow} ({100.*uflow/ntot:.1f}%) and overflow={oflow} ({100.*oflow/ntot:.1f}%) "
              f"for ntot={ntot} (den={den}) and range [{xmin},{xmax}].",pre='computeEffs: ')
  if den<=0:
    warning(f"{h_raw.GetName()!r} has zero denominator! den={den}, ntot={ntot}",pre='computeEffs: ')
  elif den<ntot:
    warning(f"Given denominator den={den} < {ntot}=ntot for {h_raw.GetName()!r}! Continuing setting den={ntot}....",
            pre='computeEffs: ')
    den = ntot
  
  # SCAN from middle bin (xmin=0 -> abs(xmax)), e.g qConf in [-0.5,0.5]
  if scanfromzero:
    if den>ntot: # common denominator: return reco efficiency first
      yield h_raw.GetXaxis().GetBinLowEdge(0), 1., 0.
    ixup = h_raw.GetXaxis().FindBin(0) # start from 0 (include bin with zero)
    while ixup<=(nxbins+1): # include overflow, which ideally should have 0% efficiency
      cut  = h_raw.GetXaxis().GetBinLowEdge(ixup)
      ixdn = h_raw.GetXaxis().FindBin(-cut)
      if cut>=abs(h_raw.GetXaxis().GetBinLowEdge(ixdn)):
        ixdn += -1 # shift left
      if ixdn>=ixup: # avoid overcount
        ixdn = ixdn-1 # shift left
      nup = h_raw.Integral(ixup,nxbins+1) # include overflow
      ndn = h_raw.Integral(imin,ixdn) if imin<=ixdn else 0
      eff = (ndn+nup)/den
      err = sqrt(eff*(1-eff)/den) # uncertainty in eff
      if verb>=2:
        cutdn, cutup = h_raw.GetXaxis().GetBinUpEdge(ixdn), h_raw.GetXaxis().GetBinLowEdge(ixup)
        print(f">>> computeEff: ndn[{imin},{ixdn}]={ndn:8.0f}, nup[{ixup},{nxbins+1}]={nup:8.0f},"
              f" cut={cut:5.2f} ({cutdn:5.2f},{cutup:5.2f}), eff={ndn+nup:8.0f}/{den:8.0f}={100.*eff:4.1f}%")
      yield cut, eff, err
      ixup += 1 # advance one bin
      if nup<=0 and ndn<=0: # reached zero efficiency => early stop
        break
  
  # SCAN from leftmost bin (xmin=0 -> xmax), e.g. raw VSjet score in [0,1]
  else:
    if den>ntot: # common denominator: return reco efficiency first
      yield h_raw.GetXaxis().GetBinLowEdge(0), 1., 0.
    for ix in range(imin,nxbins+2): # include overflow, which ideally should have 0% efficiency
      cut   = h_raw.GetXaxis().GetBinLowEdge(ix)
      npass = h_raw.Integral(ix,nxbins+1)
      eff   = npass/den # include overflow
      err   = sqrt(eff*(1-eff)/den) # uncertainty in eff
      yield cut, eff, err
      if npass<=0:
        break
  

def getCutForEff(eff,g_eff,verb=0):
  """Compute cut on raw output score for target tau ID efficiency."""
  xvals = g_eff.GetX() # assume it's already sorted
  yvals = g_eff.GetY() # assume it's already sorted
  if len(xvals)<=0:
    warning("Empty graph. Ignoring...",pre='getCutForEff: ')
    return -1
  for i in range(len(xvals)-1): # scan cut on raw output score
    xa, ya = xvals[i], yvals[i]
    xb, yb = xvals[i+1], yvals[i+1]
    if verb>=3:
      print(f">>> getCutForEff: (x,y)=({xa:.3f},{ya:.3f})_{i} and ({xb:.3f},{yb:.3f})_{i+1}")
    if yb<=eff: # interpolate (assume ordered)
      cut = (xa+(xb-xa)/(yb-ya)*(eff-ya)) if ya!=yb else xa
      if verb>=2:
        print(f">>> getCutForEff: Found (cut,eff)=({cut:.4f},{eff:.3f}) "
              f"between (x,y)=({xa:.3f},{ya:.3f})_{i} and ({xb:.3f},{yb:.3f})_{i+1} !")
      if cut<xa:
        warning(f"cut={cut:.3f}<{xa:.3f}=xa! Setting cut=xa...",pre='getCutForEff: ')
        cut = xa
      return cut
  return -1
  

def makeEffGraph(h_raw,algo,gm='real',verb=0):
  """
  Create efficiency graph from scanning raw output score,
  i.e., efficiency (or fake rate) vs. lower cut on raw output score
  """
  xvar  = f"raw{algo}_{gm}"
  #h_raw.Scale(100./ntot) # to get efficiencies in percentage
  g_eff = TGraphErrors() #nxbins+1)
  g_eff.SetTitle(f"eff_{h_raw.GetName()}")
  g_eff.SetTitle(f"Efficiency {algo} {gm};Lower cut on {xvar};Efficiency [%]")
  for i, (cut, eff, err) in enumerate(computeEff(h_raw,verb=verb)):
    g_eff.SetPoint(i,cut,100.0*eff)
    if err>1: # only plot large enough errors
      g_eff.SetPointError(i,0,100.0*err) # too small too see
  return g_eff
  

def getMisIDForEff(eff,g_roc,logy=False,verb=0):
  """Compute mis-ID for a target tau ID efficiency on a ROC curve."""
  xvals = g_roc.GetX() # assume it's already sorted
  yvals = g_roc.GetY() # assume it's already sorted
  if len(xvals)<=0:
    warning(f"Empty graph. Ignoring...",pre='getMisIDForEff: ')
    return -1
  if not logy:
    return g_roc.Eval(eff)
  for i in range(len(xvals)-1):
    xa, ya = xvals[i], yvals[i]
    xb, yb = xvals[i+1], yvals[i+1]
    if yb==0 or ya==0:
      continue
    if xb<=eff: # interpolate on logscale
      ylog = (log10(ya)+(log10(yb)-log10(ya))/(xb-xa)*(eff-xa)) if xa!=xb else xa
      misid = 10**(ylog)
      return misid
  return -1
  

def printNTaus(infile,genmatches,prefixes,verb=0):
  """Print number of taus."""
  if verb>=1:
    print(f">>> printNTaus: {infile.GetPath()}")
  if verb>=2:
    infile.ls()
  header = f">>>  \033[4mPrefix  | "+' '.join(f"{gm:>8}" for gm in genmatches)+'\033[0m'
  rows   = ""
  for prefix in prefixes:
    rows += f">>>  {prefix:<7} |"
    for gm in genmatches:
      hist  = infile.Get(f"ntau/ntau_{prefix}_{gm}")
      ntaus = hist.GetBinContent(2)
      rows += f" {ntaus:8.0f}"
    rows += "\n"
  rows += ">>>"
  print(header)
  print(rows)
  

def printWPCuts(infiles,algo,discriminants,gm_real='real',prefix='logit_qlty',denprefix=None,tag='',outdir='plots/roc',verb=0):
  """Compute cuts on raw output score (and fake rate) for given tau ID efficiencies."""
  genmatches   = CONFIG['genmatches']
  wp2eff_dicts = CONFIG['wp2eff_dicts']
  for gm in genmatches:
    print(f">>> {gm+':':<5} {infiles[gm].GetName()}")
  print(f">>> ")
  
  # GET EFFICIENCY GRAPHS
  wp2row = { } # to write to ACSII txt file
  wp2cut = { } # to write to YAML file
  for disc in discriminants:
    gm_fake = 'muon' if 'mu' in disc else 'jet' if 'jet' in disc else 'elec'
    wp2cut[disc] = { }
    wp2row[disc] = { }
    xvar   = f"raw{algo}{disc}_{prefix}"
    h_real = getHistFromFile(f"raw/{algo}/{xvar}_{gm_real}",infiles[gm_real])
    h_fake = getHistFromFile(f"raw/{algo}/{xvar}_{gm_fake}",infiles[gm_fake])
    g_real = makeEffGraph(h_real,algo,gm=gm_real,verb=verb)
    g_fake = makeEffGraph(h_fake,algo,gm=gm_fake,verb=verb)
    
    # PREPARE HEADERS
    wp2row[disc]['header'] = f"{algo}{disc} (real={gm_real}, fake={gm_fake})"
    wp2row[disc]['wp']     = "           |"
    wp2row[disc]['cut']    = "Lower cut  |"
    wp2row[disc]['eff']    = "Efficiency |"
    wp2row[disc]['misid']  = "Fake rate  |"
    assert disc in wp2eff_dicts, f"Did not find {disc!r} in wp2eff_dicts={wp2eff_dicts}..."
    
    # GET RECONSTRUCTION EFFICIENCY
    if denprefix:
      den_real = getHistFromFile(f"ntau/ntau_{denprefix}_{gm_real}",infiles[gm_real]).GetBinContent(2)
      den_fake = getHistFromFile(f"ntau/ntau_{denprefix}_{gm_fake}",infiles[gm_fake]).GetBinContent(2)
      compRecoEff = lambda h, d: ((100.*h.Integral(1,h.GetXaxis().GetNbins()+1)/d) if d>0 else -1) # include overflow
      eff   = compRecoEff(h_real,den_real)
      misid = compRecoEff(h_fake,den_fake)
      wp2row[disc]['wp']    += f"Reco.".rjust(8)
      wp2row[disc]['cut']   += f"0".rjust(8)
      wp2row[disc]['eff']   += str(eff) if eff<=0 else f"{eff:8.2f}"
      wp2row[disc]['misid'] += str(misid) if misid<=0 else f"{misid:8.3g}"
      wp2cut[disc]['Reco'] = { 'cut': 0, 'eff': eff, 'misid': misid }
    
    # GET CUT & MIS-ID
    for wp, eff in wp2eff_dicts[disc].items():
      cut   = getCutForEff(eff,g_real,verb=verb)
      misid = g_fake.Eval(cut) # interpolate
      if 'logit' in prefix: # undo logit transform
        cut = exp(cut)/(1+exp(cut))
      wp2row[disc]['wp']    += f"{wp:>9s}"
      wp2row[disc]['cut']   += f"{cut:9.4f}"
      wp2row[disc]['eff']   += f"{eff:9.2f}"
      wp2row[disc]['misid'] += f"{misid:9.3g}"
      wp2cut[disc][wp] = { 'cut': cut, 'eff': eff, 'misid': misid }
    
    # PRINT
    print(f">>> "+wp2row[disc]['header'])
    print(f">>>   \033[4m"+wp2row[disc]['wp']+'\033[0m')
    print(f">>>   "+wp2row[disc]['cut'])
    print(f">>>   "+wp2row[disc]['eff'])
    print(f">>>   "+wp2row[disc]['misid'])
    print(">>> ")
    wp2row[disc]['wp']  = wp2row[disc]['wp'].replace(' ','_')+'_'
    wp2row[disc]['bar'] = '_'*len(wp2row[disc]['wp'])
  
  # WRITE TABLE TO TXT
  outfname = os.path.join(outdir,f"wps_{algo}{tag}")
  if verb>=1:
    print(f">>> printWPCuts: Writing WP table to {outfname}.txt...")
  with open(outfname+'.txt','w') as outfile:
    outfile.write(f"# Generated by {__file__}.printWPCuts on {datetime.now():%Y-%m-%d %H:%M:%S}\n\n")
    for gm in genmatches:
      outfile.write(f"{gm+':':<5} {infiles[gm].GetName()}\n")
    outfile.write('\n')
    for disc in discriminants:
      outfile.write('\n')
      for rowkey in ['header','bar','wp','cut','eff','misid']:
        outfile.write(wp2row[disc][rowkey]+'\n')
      outfile.write('\n')
  
  # WRITE DICTIONARY TO YAML
  if verb>=1:
    print(f">>> printWPCuts: Writing WP dictionary to {outfname}.yaml...")
  with open(outfname+'.yaml','w') as outfile:
    outfile.write(f"# Generated by {__file__}.printWPCuts on {datetime.now():%Y-%m-%d %H:%M:%S}\n")
    yaml.dump(wp2cut, outfile, default_flow_style=False, sort_keys=False)
  

def main(args):
  
  # GLOBAL SETTINGS from config.yaml
  genmatches    = CONFIG['genmatches']
  tauAlgos      = CONFIG['tauAlgos']
  discriminants = CONFIG['discriminants']
  
  # USER SETTINGS
  verbosity = args.verbosity
  infnames  = args.inputFile
  outdir    = args.outdir
  era       = args.era
  tag       = args.tag
  os.makedirs(outdir,exist_ok=True)
  
  # INPUT FILES
  infile0, infiles = getROCFiles(infnames,tag=tag,genmatches=genmatches)
  
  #### PRINT WP CUTS
  ###prefixes = ['all','all2','hps','hps2','qlty']
  ###printNTaus(infile0,genmatches,prefixes,verb=verbosity)
  
  # PRINT WP CUTS
  era, etag = setera(era,infnames[0])
  for prefix in ['logit_all2','logit_hps3','logit_qlty']:
    for algo in tauAlgos:
      tag_ = etag+'_'+prefix.replace('logit_','')+tag
      denprefix = 'all2' if 'hps3' in prefix else 'all'
      printWPCuts(infiles,algo,discriminants,gm_real='real',prefix=prefix,denprefix=denprefix,tag=tag_,outdir=outdir,verb=verbosity)
  
  infile0.Close()
  for infile in infiles.values():
    infile.Close()
  

if __name__ == '__main__':
  from argparse import ArgumentParser
  description = """This script compute efficiencies and working points of tau ID algorithms."""
  parser  = ArgumentParser(description=description,epilog="Good luck!")
  addCommonROCArgs(parser, outdir='output/wps', methods=None)
  args = parser.parse_args()
  main(args)
  print(">>> Done!")
  
