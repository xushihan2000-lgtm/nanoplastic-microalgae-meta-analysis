"""One-off companion to correct_S16_source_record.R: applies the same S16 corrections to the
CSV mirror (data/effect_data.csv), rewriting only the 24 S16 rows and preserving CRLF line endings."""
import csv, io
p = 'data/effect_data.csv'
txt = open(p, 'rb').read().decode('utf-8'); nl = '\r\n' if '\r\n' in txt else '\n'
lines = txt.split(nl); hdr = next(csv.reader([lines[0]])); iS = hdr.index('StudyID')
new = {'Study': 'Nanoplastics inhibit carbon fixation in algae: The effect of aging', 'Author': 'Ziyi Sun',
       'Year': '2024', 'Country': 'China', 'Habitat': 'freshwater', 'Species': 'Chlorella', 'Phylum': 'Chlorophyta',
       'Study_key': 'nanoplastics inhibit carbon fixation in algae: the effect of aging'}
out = [lines[0]]
for l in lines[1:]:
    if l:
        r = next(csv.reader([l]))
        if r[iS] == 'S16':
            for k, v in new.items(): r[hdr.index(k)] = v
            s = io.StringIO(); csv.writer(s, lineterminator='').writerow(r); l = s.getvalue()
    out.append(l)
open(p, 'wb').write(nl.join(out).encode('utf-8'))
