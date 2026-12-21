"""
Fuel-pin model of the nuclearFuelFMU test, written in Python instead of an
FMU and loaded by the FMUSimulator function object (system/controlDict).

At the steady state all the power of a pin goes to the coolant, so that the
heat flux at the surface of the pins is

    q''(z) = f q'''_fuel(z) / a,   q'''_fuel(z) = avg L profile(z),

with avg the average power density per unit volume of fuel and profile(z)
the profile normalised to a unit integral, both sent by GeN-Foam along the
sampling line of length L, f the fuel volume per unit cell volume
(fuelFraction) and a the volumetric area of the zone, read from model.json.
If the case gives rhoCpdTdtNameFromFMU, the model returns the power stored
in the pins per unit cell volume, 0 at the steady state. A share
heatFluxShare below 1 in model.json returns that share of the power as heat
flux and the rest as stored power (to exercise both inputs); storedShare,
when given, sets the stored share instead of 1 - heatFluxShare (a sum other
than 1 exercises the correction factor of the model).

With "temperatures" in model.json the model also returns the fuel and
cladding temperatures 900 + 100 z and 700 + 100 z K (ports gfTFuel, gfTClad).
With "fuelLength", the power is rebuilt with that length, as foamForNuclear
divides the line integral by it. With "oneValue" the model returns one value
per line (the mean along it).

The ports are named <quantity><tag>, the tag naming a pin (A0, B1, ...);
model.json gives, for each tag, the zone data and the name of the axial
locations of its zone. Every exchange is appended to fuelModel.jsonl.
"""

import json

import FMU4FOAM


class fuelModel(FMU4FOAM.FMUBase):

    def __init__(self, endTime, jsonFile='FMU.json'):
        super().__init__(endTime, jsonFile)
        with open('model.json') as f:
            self.pins = json.load(f)
        self.values = {}
        self.t = 0.0
        self.log = open('fuelModel.jsonl', 'w')

    def setVar(self, key, val):
        self.values[key] = val

    def stepUntil(self, t):
        self.t = t

    @staticmethod
    def floats(text):
        return [float(x) for x in str(text).split()]

    def getVar(self, key):
        for quantity in ('gfSurfacePower', 'gfEnthalpyPower', 'gfTFuel',
                         'gfTClad'):
            if key.startswith(quantity):
                tag = key[len(quantity):]
                break
        else:
            raise KeyError(f'fuelModel: unknown port {key}')

        pin = self.pins[tag]
        z = self.floats(self.values[pin['axialLocations']])

        # Fuel and cladding temperatures, linear in z (to test their
        # interpolation)
        if quantity in ('gfTFuel', 'gfTClad'):
            T0 = 900.0 if quantity == 'gfTFuel' else 700.0
            return ' '.join(f'{T0 + 100.0*x:.17g}' for x in z)

        avg = float(self.values['gfAvgPowerDensity' + tag])
        profile = self.floats(self.values['gfAxialProfilePowerDensity' + tag])
        # foamForNuclear sends the line integral divided by fuelLength (by
        # default the sampling length) and the profile normalised over the
        # sampling points
        L = pin.get('fuelLength', z[-1] - z[0])

        # Share of the power of the pins returned as heat flux (1 at the
        # steady state); the rest is returned as stored power per unit cell
        # volume
        share = pin.get('heatFluxShare', 1.0)
        stored = pin.get('storedShare', 1.0 - share)
        qCell = [pin['fuelFraction']*avg*L*p for p in profile]
        if quantity == 'gfSurfacePower':
            out = [share*q/pin['volumetricArea'] for q in qCell]
        else:
            out = [stored*q for q in qCell]

        # One value per line (the mean), when asked
        if pin.get('oneValue'):
            out = [sum(out)/len(out)]

        record = {'t': self.t, 'port': key, 'returned': out,
                  'axialLocations': z, 'avgPowerDensity': avg,
                  'profile': profile}
        for name in ('gfTstruct', 'gfTfluid', 'gfHtc'):
            if name + tag in self.values:
                record[name] = self.floats(self.values[name + tag])
        self.log.write(json.dumps(record) + '\n')
        self.log.flush()

        return ' '.join(f'{v:.17g}' for v in out)

    def __del__(self):
        try:
            self.log.close()
        except Exception:
            pass
