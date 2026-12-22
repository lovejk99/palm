"""Extract Hirschhorn Figs. 4, 6 and 7; source data only, no model outputs."""
import base64
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import numpy as np
from PIL import Image
from source_temperature import write_csv,extract_fig6
from source_curves import fig4,fig7,fig6_centers
ROOT=Path(__file__).resolve().parents[1]
REF=ROOT/'reference'


def extract_image(page,width,name):
    svg=REF/f'{name}_page.svg'
    paper=ROOT.parents[3]/'doc/paper_Hirschhorn_2019'
    subprocess.run(['pdftocairo','-f',str(page),'-l',str(page),'-svg',str(paper),str(svg)],check=True)
    images=[e for e in ET.parse(svg).getroot().iter() if e.tag.endswith('image') and e.get('width')==str(width)]
    if len(images)!=1: raise RuntimeError(f'Unexpected source image count for {name}')
    data=images[0].get('{http://www.w3.org/1999/xlink}href').split(',',1)[1]
    png=REF/f'{name}.png';png.write_bytes(base64.b64decode(data))
    return np.asarray(Image.open(png).convert('RGB')).astype(float)


def main():
    REF.mkdir(exist_ok=True)
    print(json.dumps(fig4(extract_image(7,1033,'hirschhorn_fig4'),REF),indent=2))
    print(json.dumps(fig7(extract_image(9,1772,'hirschhorn_fig7'),REF),indent=2))
    extract_fig6(REF)
    fig6_centers(np.asarray(Image.open(REF/'hirschhorn_fig6.png').convert('RGB')).astype(float),REF)


if __name__=='__main__':
    main()
