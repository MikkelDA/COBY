class box_lower_bounds_inclusive:
    def box_lower_bounds_inclusive(self, cxmin, cymin, czmin, tolerance = 0.001):
        '''
        Returns lower bounds of a box (e.g. a solvent box) for use in half-open checks of the form:
            cxmin < x <= cxmax
        Coordinates are kept within [-pbc/2, pbc/2] (see 'coord_checker'), meaning beads can be located exactly on the lower system box face.
        If a lower bound coincides with the lower system box face, it is lowered by a small tolerance such that beads on that face are included.
        Lower bounds that are inside the system box are returned unchanged, ensuring that beads on boundaries between adjacent boxes are only counted once.
        '''
        lower_bounds = []
        for cmin, pbc in zip([cxmin, cymin, czmin], [self.pbcx, self.pbcy, self.pbcz]):
            if abs(cmin - (-pbc/2)) <= tolerance:
                cmin = cmin - tolerance
            lower_bounds.append(cmin)
        return lower_bounds
