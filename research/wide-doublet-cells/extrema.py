from itertools import combinations

def constraints(shape, word, sense=0, step=3, secant=False, minimize=False):
    from star import frame
    from parallel_bisectors import feet_by_group, number
    from equatorial_caps import equality_knots
    types,codes=shape.split('-')
    n=len(types);groups=feet_by_group(types);M=sum(map(len,groups))
    _,orders=frame(shape,word)
    def signed(z,sign):return z if sign==1 else f'(- {z})'
    out=[];supports={p:[] for p in range(M)}
    def angle_blocks(i,j,p,e,sign):
        rank,ori=orders[i][j]
        base=rank+(n-1)*(ori*(1 if i<j else -1)*sign<0)
        ray=f'z{i}_{base}';az=f'a{p}'
        # Differentiating the signed projection at p along increasing azimuth
        # gives -sin(az-ray). The signed angular height 90 is the zero at ray.
        pos=f'(or (and (>= {az} {ray})(<= {az} (+ {ray} 180)))(<= {az} (- {ray} 180)))'
        neg=f'(or (and (<= {az} {ray})(>= {az} (- {ray} 180)))(>= {az} (+ {ray} 180)))'
        chosen=neg if sense>>p&1 else pos
        if minimize and len(groups[i])==2:
            mate=next(q for q in groups[i]if p!=q)
            # Increasing azimuth moves p towards its mate when the mate is
            # in the following semicircle.
            gap=f'(- a{mate} a{p})'
            towards=f'(or (and (>= {gap} 0)(<= {gap} 180)) (<= {gap} (- 180)))'
            chosen=f'(ite {towards} {pos} {neg})'

        return f'(or {chosen} (>= {signed(f"h{p}_{e}",sign)} (/ 89999 1000)))'
    for e,(i,j) in enumerate(combinations(range(n),2)):
        t=int(codes[e]);kind,bit=divmod(t,2)
        for a,p in enumerate(groups[i]):
            for b,q in enumerate(groups[j]):
                sg=(1-2*bit)*(-1 if kind==1 and a or kind==2 and b else 1)
                x=signed(f'h{p}_{e}',sg);y=signed(f'h{q}_{e}',sg)
                act=f'act{p}x{q}'
                out.append(f'(declare-const {act} Bool)')
                cap=[f'(or (< {x} {number(a)})(> {y} {number(b)}))' for a,b in equality_knots(-14,step)]
                if secant:
                    from secants import upper
                    cap.extend(upper(x,y))
                    cap.extend(upper(signed(f'h{q}_{e}',-sg),signed(f'h{p}_{e}',-sg)))
                out.append(f'(assert (=> {act} (and '+ ' '.join(cap)+')))')
                supports[p].append(f'(and {act} {angle_blocks(i,j,p,e,sg)})')
                supports[q].append(f'(and {act} {angle_blocks(j,i,q,e,-sg)})')
    derived = [0]*n
    for e,(i,j) in enumerate(combinations(range(n),2)):
        role=int(codes[e])//2
        if role:
            outer, inner = (i,j) if role == 1 else (j,i)
            derived[outer]=max(1,derived[outer])
            if len(groups[inner])==2:
                derived[inner]=2
    for i,group in enumerate(groups):
        if len(group)!=2:continue
        lower=[45,99,152][int(types[i])]
        if types[i]!='0' and int(types[i])<=derived[i]:continue
        for p,q in (group,group[::-1]):
            diff=f'(- a{q} a{p})'if not (sense>>p&1) else f'(- a{p} a{q})'
            if minimize:
                diff=f'(- a{p} a{q})'
                supports[p].append('(or '+' '.join(f'(= {diff} {number(v)})' for v in (lower,-lower,360-lower,lower-360))+')')
            else:
                supports[p].append(f'(or (= {diff} {lower})(= {diff} (- {360-lower})))')
    for p in range(M):out.append('(assert (or '+' '.join(supports[p])+'))')
    return '\n'.join(out)
