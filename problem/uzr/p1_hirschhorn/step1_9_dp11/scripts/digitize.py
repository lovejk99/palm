"""Extract original Fig. 5 raster and source coordinates; no simulation or plotting."""
import base64
import hashlib
import json
import subprocess
import xml.etree.ElementTree as ET
import numpy as np
from PIL import Image
from config import ROOT
from source_curves import extract


def main():
    ref = ROOT/'reference'
    ref.mkdir(exist_ok=True)
    paper = ROOT.parents[3]/'doc/paper_Hirschhorn_2019'
    svg = ref/'fig5_page.svg'
    subprocess.run(['pdftocairo','-f','8','-l','8','-svg',str(paper),str(svg)],check=True)
    images = [e for e in ET.parse(svg).getroot().iter() if e.tag.endswith('image') and e.get('width')=='1033']
    if len(images)!=1:
        raise RuntimeError('Expected one 1033-pixel Fig. 5 raster on PDF page 8')
    uri = images[0].get('{http://www.w3.org/1999/xlink}href')
    original = ref/('hirschhorn_fig5_original.jpg' if uri.startswith('data:image/jpeg') else 'hirschhorn_fig5_original.png')
    original.write_bytes(base64.b64decode(uri.split(',',1)[1]))
    png = ref/'hirschhorn_fig5.png'
    Image.open(original).convert('RGB').save(png,format='PNG')
    report = extract(np.asarray(Image.open(png).convert('RGB')).astype(float),ref)
    report.update(source_pdf_sha256=hashlib.sha256(paper.read_bytes()).hexdigest(),
                  original_embedded_raster=original.name,
                  original_embedded_raster_sha256=hashlib.sha256(original.read_bytes()).hexdigest(),
                  source_raster_sha256=hashlib.sha256(png.read_bytes()).hexdigest())
    (ref/'fig5_digitization.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__ == '__main__':
    main()
