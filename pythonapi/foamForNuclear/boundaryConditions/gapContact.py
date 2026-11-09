from .contact import Contact


class GapContact(Contact):
    """
    Coupled contact boundary condition for displacement, based on a penalty method,
    with the gap gas pressure added to the contact pressure.

    The `gapContact` fvPatchField is selected in the patch subdictionary inside the
    `boundaryField` of the displacement field. It is intended to be used on a *pair*
    of `regionCoupledOFFBEAT` patches coupled via AMI. The gas pressure comes from
    the `gapGas` model.

    Options
    -------
    Same as `Contact`.
    """

    def __init__(self, value, **kwargs):
        super().__init__(value=value, **kwargs)

        self.type="gapContact"
