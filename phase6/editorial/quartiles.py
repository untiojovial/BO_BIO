"""Optional SJR source check. Run with DuckDB 1.4.4 and a local Parquet copy."""
import argparse
import hashlib
from pathlib import Path
import csv
import duckdb

URL = ('https://raw.githubusercontent.com/ikashnitsky/sjrdata/'
       'c3ed19f683b7385650d4f75e20202fd892297289/data-raw/sjr-journal/sjr_journals-2026.parquet')
SHA = 'd421c3dede704549971d9e885658152fa2add3314766000f715465189b6c4165'
if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('source',type=Path)
    parser.add_argument('--out',type=Path,default=Path(__file__).with_name('quartiles.csv'))
    args = parser.parse_args()
    if hashlib.sha256(args.source.read_bytes()).hexdigest()!=SHA:
        raise ValueError('digest mismatch')
    rows = duckdb.execute("""
        SELECT CAST(year AS INTEGER) AS year, CAST(sourceid AS BIGINT) AS sourceid, title, sjr, categories
        FROM read_parquet(?) WHERE year IN (2024,2025)
        AND sourceid IN (130080,19600157322) ORDER BY year,title
        """,[str(args.source)]).fetchall()
    if len(rows)!=4 or not all('Computer Science Applications (Q1)' in r[4] for r in rows):
        raise ValueError('unexpected archive')
    with args.out.open('w') as stream:
        writer = csv.writer(stream,lineterminator='\n')
        writer.writerow(['year','sourceid','title','sjr','categories'])
        writer.writerows(rows)
