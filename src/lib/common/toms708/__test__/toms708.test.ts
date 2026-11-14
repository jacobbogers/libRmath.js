import { describe, it, expect } from 'vitest';
import { Toms708 } from '../toms708';
import { NumberW } from '../NumberW';

// Regression tests for issue #196 and the TOMS 708 translation bugs found with it.
// Reference values: exact closed forms where noted, otherwise scipy.special.betainc / betaincc
// (Boost), which agree with R 4.6.2 to ~1e-15.

function bratio(a: number, b: number, x: number): { w: number; w1: number } {
    const w = new NumberW(0);
    const w1 = new NumberW(0);
    const ierr = new NumberW(0);
    Toms708.bratio(a, b, x, 0.5 - x + 0.5, w, w1, ierr);
    expect(ierr.val).toBe(0);
    return { w: w.val, w1: w1.val };
}

function relErr(v: number, ref: number): number {
    return Math.abs(v - ref) / Math.abs(ref);
}

const lnFact = (n: number) => {
    let s = 0;
    for (let i = 2; i <= n; i++) s += Math.log(i);
    return s;
};

describe('toms708 betaln (issue #196)', () => {
    // exact: ln B(a,b) = ln((a-1)!) + ln((b-1)!) - ln((a+b-1)!)
    it.each([
        [1, 2],
        [2, 2],
        [2, 4],
        [5, 6],
        [7, 7],
        [3, 20],
        [8, 8],
    ])('betaln(%d, %d) is exact for integers', (a, b) => {
        const ref = lnFact(a - 1) + lnFact(b - 1) - lnFact(a + b - 1);
        expect(relErr(Toms708.betaln(a, b), ref)).toBeLessThan(1e-14);
    });
});

describe('toms708 bratio (issue #196 cases)', () => {
    it.each([
        // a, b, x, lower tail, reference
        [2, 2, 0.5, 0.5], //                    pbeta(0.5, 2, 2)
        [4, 2, 0.8, 0.73728], //                pbeta(0.8, 4, 2)
        [5, 2, 0.8, 0.65536], //                pbeta(0.8, 5, 2)
        [3, 2, 0.7, 0.6517], //                 pbeta(0.7, 3, 2)
        [0.005, 0.5, 1 / 101, 0.9705022790992504], // pt(-1, 0.01) * 2
    ])('I_x(a=%s, b=%s) at x=%s', (a, b, x, ref) => {
        expect(relErr(bratio(a, b, x).w, ref)).toBeLessThan(1e-13);
    });

    it('pbinom(1, 5, 0.2) = 1 - I_0.2(2, 4)', () => {
        expect(relErr(bratio(2, 4, 0.2).w1, 0.73728)).toBeLessThan(1e-13);
    });

    it('pbinom(200, 1000, 0.2) = 1 - I_0.2(201, 800)  (basym)', () => {
        expect(relErr(bratio(201, 800, 0.2).w1, 0.518911435558743)).toBeLessThan(1e-13);
    });
});

describe('toms708 bratio (other translation bugs)', () => {
    // one case per fix; each fails by >1e-7 without its fix
    it.each([
        // a, b, x, which tail, reference
        [1, 2, 0.1, 'w', 0.19], //                                  betaln: value 2 falls through
        [0.9, 1500, 0.001, 'w1', 0.1916817611817073], //            eps was single precision
        [0.5, 800, 0.2, 'w1', 1.3188916048609702e-79], //           exparg used single-precision exponents
        [30, 0.1, 0.99, 'w', 0.09233533131062915], //               rexp parenthesization
        [0.5, 201, 0.1, 'w1', 7.818285525474757e-11], //            erfc1 coefficient indices
        [0.5, 100, 0.2, 'w1', 2.5185538210049216e-11], //           erfc1 returned 0 for 4 < x
        [1.5, 800, 0.001, 'w', 0.3409050493697482], //              brcomp branch structure
    ] as const)('I(a=%s, b=%s, x=%s) %s', (a, b, x, tail, ref) => {
        const r = bratio(a, b, x);
        expect(relErr(tail === 'w' ? r.w : r.w1, ref)).toBeLessThan(1e-12);
    });
});

describe('toms708 helpers', () => {
    it('psi (digamma)', () => {
        expect(relErr(Toms708.psi(2), 0.42278433509846713)).toBeLessThan(1e-13);
        expect(relErr(Toms708.psi(0.3), -3.502524222200133)).toBeLessThan(1e-13);
    });
    it('rexp = expm1', () => {
        expect(relErr(Toms708.rexp(-0.01), Math.expm1(-0.01))).toBeLessThan(1e-14);
        expect(relErr(Toms708.rexp(0.1), Math.expm1(0.1))).toBeLessThan(1e-14);
    });
    it('erfc1(0, x) for 4 < x', () => {
        expect(relErr(Toms708.erfc1(0, 4.5), 1.966160441542887e-10)).toBeLessThan(1e-13);
    });
});
