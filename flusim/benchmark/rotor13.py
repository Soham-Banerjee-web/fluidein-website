"""Prescribed rotating line loads for the OpenCFD incompressible PIMPLE solver.

This module supplies only the shaft source. The transient driver owns the case,
time discretisation, wake analysis and overall qualification decision.
"""
from pathlib import Path
import math
import string

from foamcase import require, vector, scalar, write
from sweep_geometry import (num, triple, disk_coefficient, transform, transpose,
                            wind_matrix, cross)


def _torque(prop, j, override):
    """Match the positive shaft map convention of dist/propulsion.js."""
    if override is not None:
        return override, 'explicit'
    q = prop.get('kqCurve')
    if q is None:
        return prop.get('kq'), 'propeller.kq'
    t = prop.get('ktCurve')
    require(type(t) is list and type(q) is list and len(q) == len(t),
            'Supply a matching Kt curve for the Kq map')
    result = None
    for i, entry in enumerate(q):
        require(type(entry) is list and len(entry) == 2 and num(entry[0], 0, 20)
                and entry[0] == t[i][0] and num(entry[1], 1e-7, 1)
                and (not i or entry[1] <= q[i-1][1]),
                'Kq must be positive, non-increasing, unscaled and match the Kt J grid')
        if not i:
            continue
        x, y = t[i-1]
        z = q[i-1][1]
        dx, dy, dz = t[i][0]-x, t[i][1]-y, q[i][1]-z
        # The maximum of J * Kt - 2pi * Kq need not fall on a knot.
        a, b = dx*dy, dx*y+x*dy-math.tau*dz
        u = min(1., max(0., -b/(2*a))) if a < 0 else float(b > 0)
        require((x+dx*u)*(y+dy*u) <= math.tau*(z+dz*u)+1e-12,
                'Useful thrust power exceeds shaft power inside the curve')
        if x <= j <= t[i][0]:
            result = z + dz*(j-x)/dx
    return result, 'propeller.kqCurve'


def apply(case, job, study, row, meta, *, kq=None, blades=3, direction=1,
          phase_deg=0, hub_ratio=.2, ramp_turns=1):
    """Replace the single steady source after sweep.prepare, before solving."""
    prop = study.get('propeller')
    disk = meta.get('disk')
    require(type(disk) is dict and type(prop) is dict and num(row.get('rpm'), 1, 12000),
            'A powered, positive-RPM actuator sweep row is required')
    d, centre = prop.get('diameter'), prop.get('center')
    require(num(d, .02, 1.00001) and triple(centre) and num(job.get('rho'), 800, 1300),
            'Invalid disk dimensions, location or density')
    require(type(blades) is int and 2 <= blades <= 8
            and type(direction) is int and direction in (-1, 1)
            and num(phase_deg, -360, 360) and num(hub_ratio, .05, .6)
            and num(ramp_turns, 0, 100), 'Check blade count, direction, phase, hub and ramp')
    j, kt = disk_coefficient(prop, row, job)
    kq, source = _torque(prop, j, kq)
    require(num(kq, 1e-7, 1), 'Supply dimensionless Kq (not 10 Kq) at this operating point')
    require(j*kt <= math.tau*kq+1e-12, 'Useful thrust power exceeds prescribed shaft power')
    frequency, rho = row['rpm']/60, job['rho']
    thrust = kt*rho*frequency**2*d**4
    torque = kq*rho*frequency**2*d**5
    mat = wind_matrix(row)
    require(all(math.dist(a, b) < 1e-10 for a,b in zip(mat, meta['bodyToWind']))
            and math.isclose(thrust, disk['thrustN'])
            and math.isclose(j, disk['advanceRatio']), 'Disk mismatch. Prepare this row again')
    shaft, port, up = map(list, transpose(mat))
    xyz = list(transform(mat, centre))
    t = disk['thickness']
    vol = math.pi*d*d*t/4
    require(math.isclose(vol, disk['targetVolume']) and 0 < t <= .25*d,
            'Invalid selection thickness')
    sigma = .06*d
    tip_speed = math.pi*d*frequency
    selection = (Path(case)/'system/topoSetDict').read_text()
    for no, sign in ((1, -1), (2, +1)):
        point = transform(mat, (centre[0]+sign*t/2, *centre[1:]))
        require('point%d %s;' % (no, vector(point)) in selection,
                'Rotor centre does not match diskCells')
    require('name diskCells;' in selection and 'radius '+scalar(.5*d)+';' in selection,
            'Incompatible disk selection')
    options = Path(case)/'constant/fvOptions'
    original = options.read_text()
    require('diskMomentum' in original and 'vectorSemiImplicitSource' in original
            and original.count('selectionMode') == 1 and 'diskCells;' in original,
            'Expected only the steady diskMomentum source before rotor installation')
    reaction = [thrust, 0., 0.]
    moment = list(cross(centre, reaction))
    moment[0] -= direction*torque
    spec = dict(model='flusim.rotor.prescribed-lines.v1', source='flusimRotor13',
                kqSource=source, rpm=row['rpm'], blades=blades, direction=direction,
                phaseDeg=phase_deg, hubRatio=hub_ratio, rampTurns=ramp_turns,
                shaftHz=frequency, bladePassHz=frequency*blades,
                maxDeltaT=min(1/(24*frequency*blades), sigma/tip_speed),
                axis=shaft, centre=xyz, port=port, up=up, radiusM=.5*d,
                sigmaM=sigma, thicknessM=t, diskVolumeM3=vol, rho=rho,
                advanceRatio=j, kt=kt, kq=kq,
                thrustN=thrust, torqueNm=torque, shaftPowerW=math.tau*frequency*torque,
                tipSpeedMps=tip_speed, openWaterEfficiency=j*kt/(math.tau*kq),
                reactionBody={'forceN':reaction, 'momentNm':moment})
    write(options, _render(spec))
    return spec


def _render(spec):
    """Allow only validated numbers into the compiled source."""
    def value(x):
        if type(x) is list and len(x) == 3:
            return 'vector(' + ', '.join(map(value, x)) + ')'
        require(type(x) in (float, int) and math.isfinite(x), 'Expected a finite rotor constant')
        return format(x, '.17e')
    keys = ('axis centre port up shaftHz radiusM sigmaM thicknessM rho phaseDeg '
            'hubRatio rampTurns thrustN torqueNm direction diskVolumeM3').split()
    constants = {k:value(spec[k]) for k in keys}
    require(type(spec['blades']) is int and 2 <= spec['blades'] <= 8,
            'Invalid blade count')
    return _CODE.substitute(constants, blades=str(spec['blades']))


_CODE = string.Template(r"""
flusimRotor13
{
    type vectorCodedSource;
    active yes;
    selectionMode cellSet;
    cellSet diskCells;
    fields (U);
    name flusimRotatingLines13;

    codeInclude
    #{
        #include <cmath>
        #include <sstream>
        #include "PstreamReduceOps.H"
    #};
    codeCorrect #{ /* no field overwrite */ #};
    codeConstrain #{ /* explicit loads only */ #};
    codeAddSup
    #{
        const labelList& ids = this->cells();
        const auto& centres = mesh().C();
        const auto& volumes = mesh().V();
        const auto& clock13 = mesh().time();
        const scalar t13 = clock13.value();
        const scalar tau13 = 6.2831853071795864769;
        const scalar turns = t13*$shaftHz;
        const scalar ramp = $rampTurns;
        const scalar fraction = (turns < ramp && ramp > 0)
            ? 0.5*(1-std::cos(0.5*tau13*turns/ramp)) : 1;
        const scalar angle = tau13*($phaseDeg/360.0 + $direction*turns);
        const vector origin13 = $centre;
        const vector axis13 = $axis;
        const vector by13 = $port;
        const vector bz13 = $up;
        const scalar R13 = $radiusM;
        const scalar hub13 = R13*$hubRatio;
        const scalar width13 = $sigmaM;
        const scalar axial13 = 0.25*$thicknessM;
        const label n13 = $blades;
        const vector along13 = std::cos(angle)*by13+std::sin(angle)*bz13;
        const vector across13 = axis13 ^ along13;
        vector rays13[n13], side13[n13];
        for (label blade=0; blade<n13; ++blade)
        {
            const scalar a = angle+tau13*blade/n13;
            rays13[blade] = std::cos(a)*by13+std::sin(a)*bz13;
            side13[blade] = axis13 ^ rays13[blade];
        }
        // Three aggregate quantities per vector reduction. Each rank, even
        // with no local disk cells, participates in the same MPI collectives.
        scalarField weights13(ids.size(), 0.0);
        vector totals13(0,0,0), first13(0,0,0), wave13(0,0,0);
        forAll(ids, i)
        {
            const label c = ids[i];
            const vector r = centres[c]-origin13;
            const scalar x = (r & axis13)/axial13;
            const scalar y = (r & along13);
            const scalar z = (r & across13);
            const scalar rad = std::sqrt(y*y+z*z);
            totals13.z() += volumes[c];
            if (rad <= hub13 || rad >= R13) continue;
            scalar w = 0;
            for (label blade=0; blade<n13; ++blade)
            {
                const scalar s = ((r & rays13[blade])-hub13)/(R13-hub13);
                if (s <= 0 || s >= 1) continue;
                const scalar p = (r & side13[blade])/width13;
                w += s*(1-s)*std::exp(-0.5*(p*p+x*x));
            }
            w *= volumes[c];
            weights13[i] = w;
            totals13.x() += w;
            totals13.y() += w*w;
            first13 += w*r;
            // Phase-lock diagnostic: blade-count Fourier component in the
            // rotating frame. A stationary disk cannot pass this over a turn.
            scalar re = 1, im = 0;
            for (label k13=0; k13<n13; ++k13)
            {
                const scalar tmp13 = (re*y-im*z)/rad;
                im = (im*y+re*z)/rad;
                re = tmp13;
            }
            wave13 += vector(w*re,w*im,0);
        }
        reduce(totals13, sumOp<vector>());
        reduce(first13, sumOp<vector>());
        reduce(wave13, sumOp<vector>());
        const scalar mass13 = totals13.x();
        if (!(mass13 > 0 && totals13.y() > 0))
            FatalErrorInFunction << "Flusim rotor has no support" << exit(FatalError);
        const scalar effective13 = mass13*mass13/totals13.y();
        const scalar coverage13 = totals13.z()/$diskVolumeM3;
        const vector centroid13 = first13/mass13;
        if (!(effective13 >= 16*n13 && coverage13 >= 0.65 && coverage13 <= 1.35
              && mag(centroid13) <= 0.1*R13))
            FatalErrorInFunction << "Flusim rotor under-resolved or clipped" << exit(FatalError);

        // Symmetric inertia of the normalized, centred stencil. Use its
        // columns for a 3x3 solve to enforce all six prescribed load components.
        vector jx13(0,0,0), jy13(0,0,0), jz13(0,0,0);
        forAll(ids, i)
        {
            const vector dr = centres[ids[i]]-origin13-centroid13;
            const scalar w = weights13[i]/mass13;
            const scalar r2 = dr & dr;
            jx13 += w*(vector(r2,0,0)-dr.x()*dr);
            jy13 += w*(vector(0,r2,0)-dr.y()*dr);
            jz13 += w*(vector(0,0,r2)-dr.z()*dr);
        }
        reduce(jx13, sumOp<vector>());
        reduce(jy13, sumOp<vector>());
        reduce(jz13, sumOp<vector>());
        const scalar determinant13 = jx13 & (jy13 ^ jz13);
        const scalar radiusCubed13 = R13*R13*R13;
        if (!(determinant13 > 1e-8*radiusCubed13*radiusCubed13))
            FatalErrorInFunction << "Singular rotor support" << exit(FatalError);
        const vector force13 = (-fraction*$thrustN)*axis13;
        const vector moment13 = (fraction*$direction*$torqueNm)*axis13;
        const vector rhs13 = moment13-(centroid13 ^ force13);
        const vector spin13 = vector(rhs13 & (jy13 ^ jz13),
                                    rhs13 & (jz13 ^ jx13),
                                    rhs13 & (jx13 ^ jy13))/determinant13;
        vector applied13(0,0,0), torque13(0,0,0);
        forAll(ids, i)
        {
            const label c = ids[i];
            const vector r = centres[c]-origin13;
            const vector f = (weights13[i]/mass13)
                *(force13+(spin13 ^ (r-centroid13)));
            // fvOptions(U) is the RHS matrix. Its stored explicit source
            // has the opposite sign. Each f is already integrated over V.
            eqn.source()[c] -= f/$rho;
            applied13 += f;
            torque13 += (r ^ f);
        }
        reduce(applied13, sumOp<vector>());
        reduce(torque13, sumOp<vector>());
        std::ostringstream line13;
        line13.precision(16);
        line13 << "FLUSIM_ROTOR " << clock13.timeIndex() << ' ' << t13 << ' '
            << clock13.deltaTValue() << ' ' << angle << ' '
            << -(applied13 & axis13) << ' ' << (torque13 & axis13) << ' '
            << mag(applied13-force13)/$thrustN << ' '
            << mag(torque13-moment13)/$torqueNm << ' '
            << coverage13 << ' ' << effective13 << ' ' << mag(centroid13)/R13
            << ' ' << wave13.x()/mass13 << ' ' << wave13.y()/mass13;
        Info << line13.str().c_str() << endl;
    #};
}
""")


def audit(log, spec):
    """Check time, loading, harmonic support and conservation, including repeated PIMPLE calls."""
    seq = {}
    calls = 0
    f = spec['shaftHz']
    q = spec['direction']*spec['torqueNm']
    thrust = spec['thrustN']
    peak_force = peak_moment = peak_dt = 0
    min_cells = min_wave = math.inf
    for line in log.splitlines():
        if not line.lstrip().startswith('FLUSIM_ROTOR '):
            continue
        fields = line.split()
        require(len(fields) == 14, 'Malformed rotating source log')
        index = int(fields[1])
        values = tuple(map(float, fields[2:]))
        require(all(map(math.isfinite, values)), 'Nonfinite rotating source diagnostics')
        t, dt, phase, load, torque, df, dm, vol, cells, offset, re, im = values
        require(t > 0 and 0 < dt <= spec['maxDeltaT']*(1+1e-7),
                'Invalid or under-resolved rotating source timestep')
        if index in seq:
            require(index == next(reversed(seq)) and values == seq[index],
                    'Changed forcing within one physical timestep')
        else:
            if seq:
                prior = next(reversed(seq))
                require(index == prior+1 and math.isclose(t-seq[prior][0], dt, abs_tol=1e-11),
                        'Missing source timestep or inconsistent clock')
            else:
                require(index == 1 and math.isclose(t, dt, abs_tol=1e-11),
                        'Expected a continuous source history from startTime 0')
            seq[index] = values
        expected = math.radians(spec['phaseDeg']) + math.tau*spec['direction']*t*f
        require(math.isclose(phase, expected, abs_tol=1e-10), 'Rotor phase mismatch')
        ramp = spec['rampTurns']
        frac = (1-math.cos(math.pi*t*f/ramp))*.5 if t*f < ramp else 1
        require(0 <= df <= 1e-7 and 0 <= dm <= 1e-7
                and abs(load/thrust-frac) <= 1e-7 and abs(torque/q-frac) <= 1e-7,
                'Applied rotor loads differ from requested thrust or signed shaft torque')
        require(.65 <= vol <= 1.35 and cells >= 16*spec['blades'] and 0 <= offset <= .1
                and .1 <= re <= 1+1e-9 and abs(im) <= .1, 'Under-resolved rotating lines')
        calls += 1
        peak_force, peak_moment = max(peak_force, df), max(peak_moment, dm)
        min_cells, min_wave = min(min_cells, cells), min(min_wave, re)
        peak_dt = max(peak_dt, dt)
    require(seq, 'Missing FLUSIM_ROTOR diagnostics. Check dynamicCode and fvOptions')
    end = seq[next(reversed(seq))][0]
    return dict(steps=len(seq), calls=calls, endTime=end, revolutions=end*f,
                rampComplete=end*f >= spec['rampTurns']-1e-9,
                maxDeltaT=peak_dt, peakRelativeForceError=peak_force,
                peakRelativeMomentError=peak_moment, minEffectiveCells=min_cells,
                minBladeHarmonic=min_wave)
