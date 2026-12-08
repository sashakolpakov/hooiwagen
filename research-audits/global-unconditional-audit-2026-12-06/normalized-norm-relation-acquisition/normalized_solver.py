"""One exact basis normalization, then two independently priced norm banks."""
import hashlib
import json
import time
import sympy as sp
from dependencies import ar,absolute
import relative_bank


def json_rows(matrix):return [[str(v) for v in row] for row in matrix.tolist()]


def transport_line(line,transport,original):
    basis=transport*sp.Matrix(line['basis'])
    action=sp.Matrix(line['action']);gram=sp.Matrix(original['gram']);j=sp.Matrix(original['action'])
    assert all(v.q==1 for v in basis)
    assert j*basis==basis*action
    actual=basis.T*gram*basis
    assert actual==sp.Matrix(line['gram'])
    return dict(kind=line['kind'],slope=line['slope'],basis=json_rows(basis),
                field_basis=json_rows(transport*sp.Matrix(line['field_basis'])),
                action=json_rows(action),gram=json_rows(actual))


def solve(original,checkpoint=lambda phase,record:None):
    start=time.monotonic();g=sp.Matrix(original['gram']);j=sp.Matrix(original['action'])
    assert g.shape==(8,8) and g==g.T and j**4==-sp.eye(8) and j.T*g*j==g
    assert all(v.q==1 for v in j)
    nstart=time.monotonic();normal=ar.exact_lll(ar.frows(g))
    t=sp.Matrix(normal['transform']);u=t.T;inverse=u.inv()
    assert abs(u.det())==1 and all(v.q==1 for v in u) and all(v.q==1 for v in inverse)
    ng=u.T*g*u;nj=inverse*j*u
    assert ng==ar.smatrix(normal['gram']) and all(v.q==1 for v in nj)
    normalized=dict(id=original['id'],gram=json_rows(ng),action=[[int(v) for v in row] for row in nj.tolist()],cap=original['cap'])
    normalization=dict(status=normal['status'],row_transform=normal['transform'],
                       column_basis=json_rows(u),inverse_basis=json_rows(inverse),
                       gram=json_rows(ng),action=json_rows(nj),
                       mu=[[str(v) for v in row] for row in normal['mu']],
                       pivots=list(map(str,normal['pivots'])),counts=normal['counts'],
                       seconds=time.monotonic()-nstart)
    checkpoint('normalization',dict(original_input=original,normalized_input=normalized,certificate=normalization))
    abs_result=absolute.solve(normalized)
    absolute_covers=[]
    for index,selector in enumerate(abs_result['selectors']):
        absolute_covers.append(dict(selector_index=index,lines=[transport_line(line,u,original) for line in selector.get('lines',[])]))
    smallest=min(map(sp.Rational,abs_result['lll']['pivots']))*original['cap']**4
    absolute_floors={name:str(scale*smallest) for name,scale in
                     [('canonical',sp.Rational(32,3)),('circle',sp.Integer(4)),('balanced',sp.Integer(1))]}
    absolute_record=dict(result=abs_result,original_line_covers=absolute_covers,
                         bank_floors_times_cap_power=absolute_floors)
    checkpoint('absolute',absolute_record)
    rel_result=relative_bank.solve(normalized,abs_result)
    relative_record=dict(result=rel_result,original_line_cover=[transport_line(line,u,original) for line in rel_result['readout']['lines']])
    checkpoint('relative',relative_record)
    return dict(original_input=original,original_input_sha256=hashlib.sha256(json.dumps(original,sort_keys=True).encode()).hexdigest(),
                normalized_input=normalized,normalization=normalization,
                original_orbit_chart=json_rows(u*sp.Matrix(abs_result['chart'])),
                absolute=absolute_record,relative=relative_record,
                seconds=time.monotonic()-start)
