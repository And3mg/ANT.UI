"""Regressions from Referee 2's second report (items 10/14, 12, 13 and 16)."""
import os

import numpy as np
import pytest

import _DICS
import _OUT
from _SUMMARY import describe_export
from antui_testlib import Gjf, basis_ecp_problems, fake_gaussian_log, run_link_opt


# ------------------------------------------------------------------ item 12
def test_molecule_free_junction_has_a_summary(junction, opt_data, dft_opts):
    """The summary took the closest molecule-electrode distance of an empty molecule."""
    lines, warnings = describe_export(junction(mol='PureMetalic'), 'ANT', opt_data(), dft_opts())
    contacts = next(l for l in lines if 'Closest contacts' in l)
    assert 'bottom-top' in contacts and 'molecule' not in contacts


def test_molecule_free_junction_exports(junction, outdir, opt_data, dft_opts):
    objs = junction(mol='PureMetalic')
    d, name = outdir()
    _OUT.Create_output(objs, d, name, opt_data(), dft_opts())
    g = Gjf(f'{d}/input{name}.gjf')
    assert len(g.elements) == objs[0].N + objs[2].N
    assert basis_ecp_problems(g) == []


def test_molecule_free_optimisation_hands_over(junction, outdir, opt_data, dft_opts):
    """With no molecule the first basis selector is a list of atom numbers, which the connector never found."""
    d, name = outdir()
    _OUT.Create_output(junction(mol='PureMetalic'), d, name, opt_data(Top='z'), dft_opts())
    fake_gaussian_log(f'{d}/input{name}.gjf')
    run_link_opt(d)
    assert basis_ecp_problems(Gjf(f'{d}/input{name}_opt.gjf')) == []


def test_default_molecule_does_not_depend_on_the_file_system_order(antui, monkeypatch):
    """os.listdir order is arbitrary on Linux; the first molecule listed is the window's default."""
    files = sorted(os.listdir('Molecules'), key=str.lower)
    monkeypatch.setattr(antui, 'listdir', lambda path: list(reversed(files)))
    names = antui.List_from_dir('Molecules', 'xyz')
    assert names == sorted(names, key=str.lower)
    assert names[0] == 'Antracene'


# ------------------------------------------------------------------ item 13
@pytest.fixture
def bromomethane():
    path = 'Molecules/zzpytest_bromomethane.xyz'
    with open(path, 'w') as f:
        f.write('5\n\nC 0.000 0.000 -0.95\nH 1.027 0.000 -1.31\nH -0.514 0.889 -1.31\nH -0.514 -0.889 -1.31\n'
                'Br 0.000 0.000 0.99\n')
    yield 'zzpytest_bromomethane'
    os.remove(path)


@pytest.mark.parametrize('xy', [(0.0, 0.0), (0.7, -0.4)])
def test_two_letter_element_keeps_its_basis_after_the_optimisation(junction, outdir, opt_data, dft_opts,
                                                                   bromomethane, xy):
    """Br is listed first ('Br 0') and the connector looked for a one-letter selector, so Br lost its basis."""
    objs = junction(mol=bromomethane)
    objs[1].spatial_coords = np.array([*xy, objs[1].spatial_coords[2]])
    d, name = outdir()
    _OUT.Create_output(objs, d, name, opt_data(Molecule='all'), dft_opts())
    g = Gjf(f'{d}/input{name}.gjf')
    fake_gaussian_log(f'{d}/input{name}.gjf', {s[0]: 0.1 for s in g.symbols[objs[0].N:objs[0].N + objs[1].N]})
    run_link_opt(d)
    opt = Gjf(f'{d}/input{name}_opt.gjf')
    assert 'Br' in opt.elements
    assert basis_ecp_problems(opt) == []


def test_connector_refuses_an_atom_without_basis():
    ns = {}
    exec(open('PythonRutines/CommonLink.txt').read(), ns)
    basis = 'C H 0\nlanl2dz\n****\n1 2\nlanl2dz\n****\n\n'
    ns['check_basis_coverage'](['Au', 'Au', 'C', 'H'], basis)      # by number and by element
    with pytest.raises(RuntimeError, match='Br5'):
        ns['check_basis_coverage'](['Au', 'Au', 'C', 'H', 'Br'], basis)


# ------------------------------------------------------------------ items 10 and 14
@pytest.mark.parametrize('value', ['', '   # no path yet'])
def test_blank_ant_path_is_a_warning(tmp_path, value):
    text = open('USER_CONF.txt').read()
    lines = text.split('\n')
    k = next(i for i, l in enumerate(lines) if l.strip() == 'ANTDIRcall')
    lines[k + 1] = value
    conf = tmp_path / 'USER_CONF.txt'
    conf.write_text('\n'.join(lines))
    try:
        _DICS.load_user_conf(str(conf))
        assert _DICS.UserInfo['ANTDIRcall'] == ''
        assert any('ANTDIRcall' in w for w in _DICS.site_config_warnings())
    finally:
        _DICS.load_user_conf()


# ------------------------------------------------------------------ item 16
@pytest.mark.parametrize('frm,to,by,expected', [
    (0, 90, 15, [0, 15, 30, 45, 60, 75, 90]),
    (0, 100, 30, [0, 30, 60, 90]),
    (0, 80, 30, [0, 30, 60]),
    (90, 0, -30, [90, 60, 30, 0]),
    (10, 70, 20, [10, 30, 50, 70]),
])
def test_rotation_scan_never_passes_the_end_angle(antui, frm, to, by, expected):
    angles = antui.rotation_angles(frm, to, by)
    assert list(angles) == expected
    note = antui.rotation_note(to, angles)
    assert (note == '') == (expected[-1] == to)
    if note:
        assert f'last angle is {expected[-1]:g}' in note


def test_rotation_summary_warns_when_the_end_angle_is_not_reached(antui, junction, opt_data, dft_opts):
    angles = antui.rotation_angles(0, 100, 30)
    params = dict(angles=angles, components=(False, True, False), soc=False, note=antui.rotation_note(100, angles))
    _, warnings = describe_export(junction(), 'rotation', opt_data(), dft_opts(), params=params)
    assert any('last angle is 90' in w for w in warnings)
