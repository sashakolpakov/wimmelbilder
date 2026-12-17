"""Read one coherent SQLite snapshot of the matched-control experiment."""
import datetime as dt
import json
from pathlib import Path
import sqlite3

root=Path(__file__).resolve().parent
with sqlite3.connect((root/'trials.sqlite3').as_uri()+'?mode=ro',uri=True) as db:
    db.execute('begin')
    start=float(db.execute("select v from meta where k='start'").fetchone()[0])
    states=dict(db.execute('select state,count(*) from trials group by state'))
    rows=db.execute("""select arm,json_extract(result,'$.B1'),count(*),
        count(distinct json_extract(result,'$.torsor_id')),sum(json_extract(result,'$.linked_cells')),
        sum(json_extract(result,'$.left_self_cells')),sum(json_extract(result,'$.right_self_cells')),
        sum(state='hit') from trials where state in ('clear','hit') group by arm,2 order by arm,2""").fetchall()
    print(json.dumps({'read_utc':dt.datetime.now(dt.timezone.utc).isoformat(),
        'wall_budget_seconds':36000,
        'start_utc':dt.datetime.fromtimestamp(start,dt.timezone.utc).isoformat(),
        'states':states,'completed_distinct_inputs':len({r[0] for r in rows}),
        'split_distinct_inputs':len({r[0] for r in rows if r[-1]}),
        'columns':['control_index','B1','completed_seeds','distinct_torsors','linked_pairs','left_self_pairs','right_self_pairs','hit_seeds'],
        'groups':rows},indent=2))
