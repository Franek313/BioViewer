#!/usr/bin/env python3
"""BioViewer — serwer statyczny + API analizy sekwencji (Biopython).

Uruchom:  .venv/bin/python server.py   ->  http://localhost:8000
"""
import json
import re
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
from Bio.Seq import Seq

AA_NAMES = {
    'A': 'Alanina', 'R': 'Arginina', 'N': 'Asparagina', 'D': 'Kwas aspargowy',
    'C': 'Cysteina', 'Q': 'Glutamina', 'E': 'Kwas glutaminowy', 'G': 'Glicyna',
    'H': 'Histydyna', 'I': 'Izoleucyna', 'L': 'Leucyna', 'K': 'Lizyna',
    'M': 'Metionina', 'F': 'Fenylalanina', 'P': 'Prolina', 'S': 'Serina',
    'T': 'Treonina', 'W': 'Tryptofan', 'Y': 'Tyrozyna', 'V': 'Walinia',
    '*': 'STOP',
}
HYDROPHOBIC = set('AVILMFWP')          #classify: H = hydrofobowe, P = polarne, C = naładowane
POLAR = set('STNQYCG')


def analyze(seq: str) -> dict:
    s = Seq(seq)
    rna = str(s.transcribe())
    protein = str(s.translate())
    residues = [{
        'aa': aa,
        'name': AA_NAMES.get(aa, aa),
        'cls': 'H' if aa in HYDROPHOBIC else ('P' if aa in POLAR else 'C'),
    } for aa in protein]
    gc = 100.0 * (seq.count('G') + seq.count('C')) / len(seq) if seq else 0.0
    return {'length': len(seq), 'gc': round(gc, 1),
            'rna': rna, 'protein': protein, 'residues': residues}


class Handler(SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory='static', **kwargs)

    def do_POST(self):
        if self.path != '/api/analyze':
            self.send_error(404)
            return
        try:
            length = int(self.headers.get('Content-Length', 0))
            body = json.loads(self.rfile.read(length) or b'{}')
            seq = str(body.get('seq', '')).strip().upper().replace(' ', '')
            if not re.fullmatch(r'[ATCG]{1,200}', seq):
                self._json(400, {'error': 'Only A, T, C, G allowed (max 200 nt).'})
                return
            self._json(200, analyze(seq))
        except Exception as e:
            self._json(400, {'error': str(e)})

    def end_headers(self):
        self.send_header('Cache-Control', 'no-store')   # always fresh on reload
        super().end_headers()

    def _json(self, code, obj):
        data = json.dumps(obj).encode()
        self.send_response(code)
        self.send_header('Content-Type', 'application/json; charset=utf-8')
        self.send_header('Content-Length', str(len(data)))
        self.end_headers()
        self.wfile.write(data)


if __name__ == '__main__':
    print('BioViewer: http://localhost:8000')
    ThreadingHTTPServer(('127.0.0.1', 8000), Handler).serve_forever()
