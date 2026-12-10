"""P7a: conditional joint diffuse and compact scene on fixed BK5N support.
Hybrid fine/coarse means, no production algorithm or calibrated likelihood.
"""
from __future__ import annotations
import argparse, hashlib, io, json, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.special import gammainc, gammaincinv
from scipy.optimize import least_squares
from benchmark_kdg61_spatial_injection import joint_transform
from benchmark_bk5n_geometry import (read, AP_SHA, AP_COMMIT, SCENE_SHA,
    TARGET, BRICK, RELEASE, REGION, BANDS, FIT_BANDS, DOWNLOAD_SHA,
    MOFFAT_SHA, TARGET_ID, ident, offsets, sha, clean)
from benchmark_kdg61_sky import circle_union
from benchmark_kdg61_aperture import significant_astrometry
from benchmark_kdg61_spatial_injection import (block_system, verify_partition,
    fit_blocks, self_test, ellipse, total, TILE, NS, annular_support, sersic_intensity)
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

P6_SHA="b618eace2f96d3f75427cba967638ad779152cd7663a4be5e9e49815139bcd12"
P4_SHA="9f3751f4863490fd01714d30c721404c8bc7a4213517c386436c16cbdc0ba479"
P5_SHA="f602309e5f62f7695981bf2de97cd3cdafe3370bc0f14f4d7e6f2a8548b27e75"
SOURCE_ID=("1508p682",3541,"",0)
GEO_SHA="abdfa73d6a968773bef69faf61e9f4d0465dc3962f13e984051ba7061518be22"
GEO_COMMIT="931b3b92ceb1d8f35b3386bd0a02a67fff05b27a"
FROZEN_BLOB="47ea0675aa2533349d66456f1205f369bab2a88f"
REFERENCE="constant_3fwhm_120:all:soft_l1"
STRESS="constant_3fwhm_120:complement_stress:soft_l1"
SKIES=("zero","constant_3fwhm_120","main_only_constant_stress")
THRESHOLDS=dict(ring_min=.8,cumulative_min=.9,sector_min=.5)


def compact_templates(shape, cx, cy, scale, re, kernels):
    # Bilinear unit impulse and circular Gaussian (Re as explicit hypothesis).
    iy,ix=int(np.floor(cy)),int(np.floor(cx))
    point=np.zeros(shape)
    for dy in (0,1):
        for dx in (0,1):
            point[iy+dy,ix+dx]=(1-abs(cy-iy-dy))*(1-abs(cx-ix-dx))
    y,x=np.indices(shape,dtype=float);sigma=re/scale/np.sqrt(2*np.log(2))
    gauss=np.zeros(shape)
    for dy in (np.arange(8)+.5)/8-.5:
        for dx in (np.arange(8)+.5)/8-.5:
            gauss+=np.exp(-((x+dx-cx)**2+(y+dy-cy)**2)/(2*sigma**2))
    gauss/=gauss.sum()
    result={}
    for name,v in (("point",point),("gaussian",gauss)):
        result[name]=[fftconvolve(v,kernels[b],mode="same") for b in FIT_BANDS]
        for im in result[name]:
            np.testing.assert_allclose(im.sum(),1.,rtol=1e-10,atol=1e-12)
    return result

def make_groups(use, fine, union, origin):
    # Exact disjoint groups, aligned with native pixel origin.
    x0,y0=origin; yy,xx=np.indices(use.shape)
    keys=np.column_stack(((~fine[use]).astype(int),
        np.where(fine[use],(yy[use]+y0)//4,(yy[use]+y0)//TILE),
        np.where(fine[use],(xx[use]+x0)//4,(xx[use]+x0)//TILE),
        np.where(fine[use],0,union[use].astype(int))))
    uniq,idx=np.unique(keys,axis=0,return_inverse=True)
    groups=np.full(use.shape,-1,int);groups[use]=idx
    counts=np.bincount(idx,minlength=len(uniq))
    assert counts.sum()==use.sum()
    return uniq,groups,counts

def group_mean(values,groups,counts):
    m=groups>=0
    return np.bincount(groups[m],weights=np.asarray(values)[m],minlength=len(counts))/counts

def response_matrix(rad,nodes,groups,counts,kernel):
    # Exact local adjoint of sampled radial interpolation; no fine/coarse overlap.
    from scipy.ndimage import find_objects
    step=nodes[1]-nodes[0];hy,hx=np.array(kernel.shape)//2;ny,nx=rad.shape
    rows=[]
    for j,sl in enumerate(find_objects(groups+1,max_label=len(counts))):
        if sl is None:raise ValueError("Empty group")
        sy,sx=sl;ya,yb=sy.start,sy.stop;xa,xb=sx.start,sx.stop
        ly,ry=max(0,ya-hy),min(ny,yb+hy);lx,rx=max(0,xa-hx),min(nx,xb+hx)
        mask=np.zeros((ry-ly,rx-lx))
        mask[ya-ly:yb-ly,xa-lx:xb-lx]=(groups[sl]==j)
        adj=fftconvolve(mask,kernel[::-1,::-1],mode="same")
        if adj.min()<-1e-10:raise ValueError("Negative adjoint mass")
        adj=np.maximum(adj,0)/counts[j]
        rr=rad[ly:ry,lx:rx]/step;lo=np.floor(rr).astype(int);alpha=rr-lo
        h=np.bincount(lo.ravel(),weights=(adj*(1-alpha)).ravel(),minlength=len(nodes))
        h+=np.bincount((lo+1).ravel(),weights=(adj*alpha).ravel(),minlength=len(nodes))
        np.testing.assert_allclose(h.sum(),1.,rtol=1e-10,atol=1e-10)
        rows.append(h)
    return np.asarray(rows)

def fit_scene(data,sigma,response,nodes,template,start,counts,core,node,area,*,profile_rows=None):
    has=template is not None
    if profile_rows is not None:
        profile_rows=np.asarray(profile_rows)
        if profile_rows.shape!=(len(data),) or profile_rows.dtype.kind!="b" or np.any(profile_rows&core):
            raise ValueError("Invalid outer profile rows")
    # Compact flux in nMgy, nonnegative; zero is meaningful boundary.
    lower=np.r_[np.log([.0001,5.,.35]*2),[0.,0.] if has else []]
    upper=np.r_[np.log([2.,120.,4.]*2),[100.,100.] if has else []]
    def prediction(z):
        p=np.exp(z[:6].reshape(2,3))
        gal=np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
        comp=template*z[6:] if has else np.zeros_like(gal)
        return gal,comp
    def raw(z):
        gal,comp=prediction(z);r=(gal+comp-data)/sigma
        if profile_rows is not None:
            r=np.where(profile_rows[:,None],np.maximum(r,0.),r)
        return r
    def objective(z):return joint_transform(raw(z)).ravel()
    fits=[]
    for flux0 in ((.1,5.,20.) if has else (0.,)):
        initial=np.r_[np.log(start).ravel(),[flux0,flux0] if has else []]
        fits.append(least_squares(objective,initial,bounds=(lower,upper),max_nfev=250,
            ftol=1e-8,xtol=1e-8,gtol=1e-8))
    f=min(fits,key=lambda a:a.cost)
    p=np.exp(f.x[:6].reshape(2,3));gal,comp=prediction(f.x);res=data-gal-comp
    nuisance=np.zeros_like(res)
    if profile_rows is not None:
        nuisance[profile_rows]=np.maximum(res[profile_rows],0.)
        res=res-nuisance
    # Unpenalized standardized forward Jacobian; independent from robust transform.
    j=np.empty((data.size,len(f.x)))
    for i in range(len(f.x)):
        h=1e-5*max(1.,abs(f.x[i]))
        a=f.x.copy();b=f.x.copy()
        a[i]=max(lower[i],a[i]-h);b[i]=min(upper[i],b[i]+h)
        j[:,i]=((raw(b)-raw(a))/(b[i]-a[i])).ravel()
    norm=np.linalg.norm(j,axis=0)
    singular=np.linalg.svd(j/np.where(norm>0,norm,1.),compute_uv=False)
    rank=int(np.linalg.matrix_rank(j));rank_scaled=int(np.linalg.matrix_rank(j/np.where(norm>0,norm,1.)))
    close=np.minimum(f.x-lower,upper-f.x)<1e-5
    boundary=close|(f.active_mask!=0)
    flux=np.array([total(*v,node[2],area) for v in p])
    result=dict(status="DIAGNOSTIC_NOT_ADOPTED" if f.success and rank_scaled==len(f.x) and not boundary[:6].any() and not (has and np.any(100-f.x[6:]<1e-5)) else "BLOCKED_FIT",
        success=bool(f.success),nfev=f.nfev,parameters=p,compact_flux_nMgy=f.x[6:] if has else [0.,0.],
        galaxy_total_nMgy=flux,galaxy_AB=22.5-2.5*np.log10(flux),
        objective=float(2*f.cost),all_start_objectives=[float(2*a.cost) for a in fits],
        active_or_near_bounds=boundary,compact_zero_boundary=bool(has and np.any(f.x[6:]<1e-5)),
        compact_upper_boundary=bool(has and np.any(100-f.x[6:]<1e-5)),
        raw_jacobian_rank=rank,scaled_raw_jacobian_rank=rank_scaled,
        column_scaled_singular_values=singular,scaled_condition=float(singular[0]/singular[-1]) if singular[-1]>0 else None,
        residual_signed_nMgy=(res*counts[:,None]).sum(axis=0),
        core_residual_signed_nMgy=(res[core]*counts[core,None]).sum(axis=0),
        outer_residual_signed_nMgy=(res[~core]*counts[~core,None]).sum(axis=0),
        core_abs_group_flux_residual_nMgy=(abs(res[core])*counts[core,None]).sum(axis=0),
        outer_abs_group_flux_residual_nMgy=(abs(res[~core])*counts[~core,None]).sum(axis=0),
        galaxy_support_nMgy=(gal*counts[:,None]).sum(axis=0),
        compact_support_nMgy=(comp*counts[:,None]).sum(axis=0),
        observed_support_nMgy=(data*counts[:,None]).sum(axis=0),
        standardized_residuals=-res/sigma)
    if profile_rows is not None:
        result.update(nuisance_support_nMgy=counts@nuisance,unprofiled_standardized_residuals=(gal+comp-data)/sigma,
                      n_profiled_positive_rows=np.sum(nuisance>0,axis=0))
    return result

def group_self_test():
    yy,xx=np.indices((45,47));rad=np.hypot(xx-23,yy-22)
    use=(rad<14)&((xx+yy)%7!=0);fine=rad<8;union=xx%3==0
    keys,g,n=make_groups(use,fine,union,(5,7))
    k=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    v=np.exp(-nodes/4)
    im=fftconvolve(np.interp(rad,nodes,v),k,mode="same")
    np.testing.assert_allclose(response_matrix(rad,nodes,g,n,k)@v,group_mean(im,g,n),rtol=1e-10,atol=1e-12)
    np.testing.assert_allclose((group_mean(im,g,n)*n).sum(),im[use].sum(),rtol=1e-12)

# CORE-03d: finite, artificial redistribution scenarios, not measured wings.
STRESS_PARENT_SHA="009d2f28865b4b0a6ec24ffb665cf972c2fb039624388c9cb0be8a50239deca3"
BRIDGE_SHA="411f5d8c29b8a942dc0f4d5329160920c1272d10277285b50dce9f365374bd84"
BRIDGE_COMMIT="8cbfc7907aaf9a83ada538f0992bce1449d339d1"
STRESS_RINGS=((4.,8.),(8.,22.))
STRESS_CASES=tuple((f"{int(lo)}_{int(hi)}_both_{int(f*100)}pct",lo,hi,(f,f))
                   for lo,hi in STRESS_RINGS for f in (.01,.03,.05)) + (
                   ("8_22_g_5pct",8.,22.,(.05,0.)),
                   ("8_22_r_5pct",8.,22.,(0.,.05)))


def stress_ring_kernel(fwhm, lo, hi):
    """Circular constant per-unit-area artificial component, native pixel centers."""
    if not (np.isfinite(fwhm) and fwhm>0 and 0<lo<hi):
        raise ValueError("Invalid stress-ring geometry")
    half=int(np.ceil(hi*fwhm))
    yy,xx=np.mgrid[-half:half+1,-half:half+1]
    radius=np.hypot(xx,yy)/fwhm
    k=((radius>=lo)&(radius<hi)).astype(float)
    if k.sum()<=0:
        raise ValueError("Empty stress ring")
    k/=k.sum()
    return k


def stress_self_test():
    k=stress_ring_kernel(2.,4.,8.)
    assert k.shape==(33,33) and k[16,16]==0 and k.min()==0
    np.testing.assert_allclose(k.sum(),1.,atol=1e-14)
    np.testing.assert_array_equal(k,k[::-1,::-1])
    yy,xx=np.indices((61,63),dtype=float)
    rad=np.hypot(xx-31,yy-30)
    use=(rad<8)&((xx+yy)%5!=0)
    _,g,n=make_groups(use,rad<4,xx%3==0,(0,0))
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    v=np.exp(-nodes/12)
    resp=response_matrix(rad,nodes,g,n,k)
    np.testing.assert_allclose(resp@v,group_mean(fftconvolve(np.interp(rad,nodes,v),k,mode="same"),g,n),
                               rtol=1e-10,atol=1e-12)
    return True


def run_psf_stress(out, previous, bridge, w, x0,y0,x1,y1, node, area,
                   scale,cx,cy,source,groups,counts,core,nodes,response,
                   models,data,formal,scales,skies,start,kernels):
    # The original pixel measurements, geometry, masks, and weights never change.
    if out["support_sha256"]!=previous["support_sha256"] or out["candidate_source"]!=previous["candidate_source"]:
        raise ValueError("Frozen P7a support/source differs")
    for name,value in (("group_keys",out["group_keys"]),("counts",counts)):
        np.testing.assert_array_equal(value,previous[name])
    for name,value in (("raw_mean_nMgy_pix",data),("formal_mean_variance",formal)):
        np.testing.assert_allclose(value,previous[name],rtol=1e-10,atol=1e-12)
    for name,value in out["compact_response"].items():
        np.testing.assert_allclose(value,previous["compact_response"][name],rtol=1e-10,atol=1e-12)
    for name,value in scales.items():
        np.testing.assert_allclose(value,previous["scales"][name],rtol=1e-10,atol=1e-12)
    for name,value in skies.items():
        np.testing.assert_allclose(value,previous["skies"][name],rtol=1e-10,atol=1e-12)
    stress_self_test()
    baseline={}
    def fit_grid(resp,mod,grid):
        results={}
        for name,template in mod.items():
            for policy,sig in scales.items():
                for sky,off in skies.items():
                    key=name+":"+policy+":"+sky
                    q=fit_scene(data-off,sig,resp,grid,template,start,counts,core,node,area)
                    np.testing.assert_allclose(np.asarray(q["galaxy_support_nMgy"])+q["compact_support_nMgy"]+q["residual_signed_nMgy"],
                                               q["observed_support_nMgy"],rtol=1e-10,atol=1e-9)
                    results[key]=q
        return results
    baseline=fit_grid(response,models,nodes)
    if set(baseline)!=set(previous["target_fits"]):
        raise ValueError("Frozen fit inventory differs")
    for key,q in baseline.items():
        old=previous["target_fits"][key]
        if q["status"]!=old["status"] or q["status"]!="DIAGNOSTIC_NOT_ADOPTED":
            raise ValueError("Baseline fit status differs: "+key)
        for field in ("parameters","compact_flux_nMgy","galaxy_AB","objective"):
            np.testing.assert_allclose(q[field],old[field],rtol=2e-5,atol=2e-6,
                                       err_msg=key+" "+field)
    print("CORE-03d: all 18 baseline fits replayed",flush=True)
    fwhm={b:float(bridge["bands"][b]["core_wing_bridge"]["fwhm_pix"]) for b in FIT_BANDS}
    wing_kernels={(lo,hi):{b:stress_ring_kernel(fwhm[b],lo,hi) for b in FIT_BANDS}
                  for lo,hi in STRESS_RINGS}
    # Extend ONLY the analytic model grid. Never load, invent, or fit observed
    # pixels outside the frozen crop. This avoids artificial truncation of
    # light entering the measured support from outside the crop.
    pad=max(k.shape[0]//2 for ks in wing_kernels.values() for k in ks.values())+2
    yy,xx=np.mgrid[y0-pad:y1+pad,x0-pad:x1+pad]
    ra,dec=w.all_pix2world(xx,yy,0)
    east,north=offsets(ra,dec)
    padded_rad,_=ellipse(east,north,node)
    padded_groups=np.pad(groups,pad,constant_values=-1)
    if padded_groups.shape!=padded_rad.shape or not np.isfinite(padded_rad).all():
        raise ValueError("Invalid analytic model padding")
    extended_nodes=np.arange(0,max(nodes[-1],np.ceil(padded_rad.max()*4)/4+.25)+.001,.25)
    np.testing.assert_array_equal(extended_nodes[:len(nodes)],nodes)
    base_response=[np.pad(v,((0,0),(0,len(extended_nodes)-len(nodes)))) for v in response]
    wing_response={}
    wing_templates={}
    for ring,ks in wing_kernels.items():
        rr=[response_matrix(padded_rad,extended_nodes,padded_groups,counts,ks[b]) for b in FIT_BANDS]
        for j,b in enumerate(FIT_BANDS):
            direct=fftconvolve(np.interp(padded_rad,extended_nodes,
                       sersic_intensity(extended_nodes,*start[j])),ks[b],mode="same")
            np.testing.assert_allclose(rr[j]@sersic_intensity(extended_nodes,*start[j]),
                       group_mean(direct,padded_groups,counts),rtol=1e-10,atol=1e-12)
        wing_response[ring]=rr
        compact=compact_templates(padded_rad.shape,cx+pad,cy+pad,scale,float(source["shape_r_arcsec"]),ks)
        wing_templates[ring]={name:np.column_stack([group_mean(v,padded_groups,counts) for v in vs])
                             for name,vs in compact.items()}
        print("CORE-03d: wing response",ring,flush=True)
    results={}
    for label,lo,hi,fractions in STRESS_CASES:
        ring=(lo,hi)
        resp=[(1.-f)*v+f*u for f,v,u in zip(fractions,base_response,wing_response[ring])]
        for v in resp:
            np.testing.assert_allclose(v.sum(axis=1),1.,rtol=1e-10,atol=1e-10)
        mod={"galaxy_only":None}
        for name in ("point","gaussian"):
            mod[name]=models[name]*(1.-np.asarray(fractions)[None,:])+wing_templates[ring][name]*np.asarray(fractions)[None,:]
        fits=fit_grid(resp,mod,extended_nodes)
        deltas={}
        for key,q in fits.items():
            old=baseline[key]
            if q["status"]!="DIAGNOSTIC_NOT_ADOPTED":
                deltas[key]=dict(status="BLOCKED_FIT",delta_mag=None)
                continue
            dm=np.asarray(q["galaxy_AB"])-old["galaxy_AB"]
            p=np.asarray(q["parameters"]); op=np.asarray(old["parameters"])
            deltas[key]=dict(status="PAIRED_DIAGNOSTIC",delta_mag=dm,delta_color_gr=float(dm[0]-dm[1]),
                relative_re_change=p[:,1]/op[:,1]-1.,delta_n=p[:,2]-op[:,2],
                delta_compact_flux_nMgy=np.asarray(q["compact_flux_nMgy"])-old["compact_flux_nMgy"],
                delta_objective=q["objective"]-old["objective"])
        results[label]=dict(ring_fwhm=[lo,hi],fraction_by_band=dict(zip(FIT_BANDS,fractions)),fits=fits,paired_deltas=deltas)
        print("CORE-03d:",label,sum(q["status"]=="DIAGNOSTIC_NOT_ADOPTED" for q in fits.values()),"/18",flush=True)
    out.update(core03d_status="ARTIFICIAL_PSF_STRESS_NOT_ADOPTED",
               wings_validated=False,spatial_transfer_validated=False,noise_covariance_calibrated=False,
               core_only=True,baseline_replay_pass=True,stress_self_test_pass=True,
               psf_stress_policy="Finite unit-mass core + artificial discrete uniform annulus. Not a calibrated physical PSF or confidence bound. Only analytic diffuse/compact model grid padded; core response exactly frozen. No additional neighbor-light model or refitted sky/geometry. No source membership or science adoption.",
               fwhm_pix=fwhm,analytic_padding_pix=pad,band_order=list(FIT_BANDS),
               n_baseline_fits=len(baseline),n_stress_fits=sum(len(v["fits"]) for v in results.values()),
               target_fits=baseline,stress_cases=results)


# SCENE-06e: finite catalogue-shaped central-source hypotheses on P7a support.
SCENE_MORPHOLOGY_SHA="47fe5909007f94679c7edf3281f5d69f1da4a583720509f9d3d623198b4c1860"


def finite_elliptical_template(shape,cx,cy,jac,source,n,kernels):
    """Finite 12Re Sersic hypothesis; integrate native pixels then convolve.

    jac maps local native dx,dy into east,north arcsec. Catalogue shape
    is a hypothesis, not a reconstruction of the Tractor renderer.
    Normalize the intrinsic finite template, not the observed footprint.
    """
    jac=np.asarray(jac,float)
    re=float(source["shape_r_arcsec"])
    e1,e2=float(source["shape_e1"]),float(source["shape_e2"])
    e=np.hypot(e1,e2)
    if jac.shape!=(2,2) or not np.isfinite(jac).all() or not (np.isfinite(re) and re>0 and 0<=e<.95) or n not in (1.,4.):
        raise ValueError("Invalid catalogue morphology")
    minscale=np.linalg.svd(jac,compute_uv=False)[-1]
    if minscale<=0:
        raise ValueError("Singular local WCS")
    q=(1-e)/(1+e);pa=-.5*np.arctan2(e2,e1)
    h=int(np.ceil(12*re/minscale))+2
    x0=int(np.floor(cx))-h;y0=int(np.floor(cy))-h
    yy,xx=np.mgrid[y0:y0+2*h+3,x0:x0+2*h+3]
    bn=gammaincinv(2*n,.5)
    def integrate(samples):
        v=np.zeros(xx.shape)
        offsets=(np.arange(samples)+.5)/samples-.5
        for dy in offsets:
            for dx in offsets:
                x=xx+dx-cx;y=yy+dy-cy
                east=jac[0,0]*x+jac[0,1]*y
                north=jac[1,0]*x+jac[1,1]*y
                major=east*np.sin(pa)+north*np.cos(pa)
                minor=east*np.cos(pa)-north*np.sin(pa)
                radius=np.hypot(major,minor/q)/re
                v+=np.where(radius<=12.,np.exp(-bn*radius**(1/n)),0.)
        return v/samples**2
    prev=integrate(8)
    checks=[]
    for samples in (16,32,64):
        a=integrate(samples)
        if a.sum()<=0 or not np.isfinite(a).all():
            raise ValueError("Empty finite profile")
        l1=float(np.abs(a/a.sum()-prev/prev.sum()).sum())
        integral_change=float(abs(a.sum()/prev.sum()-1))
        checks.append(dict(samples=samples,normalized_l1=l1,relative_integral_change=integral_change))
        if max(l1,integral_change)<=.005:
            break
        prev=a
    if max(l1,integral_change)>.005:
        return dict(status="BLOCKED_QUADRATURE",checks=checks),None
    a/=a.sum()
    result=[]
    for b in FIT_BANDS:
        k=kernels[b];hy,hx=np.array(k.shape)//2
        v=fftconvolve(a,k,mode="full")
        if v.min()<-1e-12:
            raise ValueError("Negative finite morphology response")
        v=np.maximum(v,0.)
        np.testing.assert_allclose(v.sum(),1.,rtol=0,atol=1e-12)
        y,x=y0-hy,x0-hx
        if min(x,y)<0 or y+v.shape[0]>shape[0] or x+v.shape[1]>shape[1]:
            raise ValueError("Finite template outside analytic crop")
        im=np.zeros(shape);im[y:y+v.shape[0],x:x+v.shape[1]]=v
        result.append(im)
    return dict(status="FINITE_CATALOGUE_HYPOTHESIS",index=n,re_arcsec=re,q=q,pa_deg=np.rad2deg(pa),
                local_jacobian_arcsec_pix=jac,cutoff_re=12.,analytic_intrinsic_fraction=float(gammainc(2*n,bn*12**(1/n))),
                quadrature_checks=checks),result


def scene06e_self_test():
    k=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    source=dict(shape_r_arcsec=1.05,shape_e1=.23,shape_e2=.17)
    for n in (1.,4.):
        qa,im=finite_elliptical_template((160,160),80.3,79.8,np.diag([-.262,.262]),source,n,{b:k for b in FIT_BANDS})
        assert qa["status"]=="FINITE_CATALOGUE_HYPOTHESIS"
        np.testing.assert_allclose([v.sum() for v in im],1.,atol=1e-12)
    nodes=np.arange(0.,101.)
    response=[np.eye(len(nodes))]*2
    p=np.array([[.018,26.,.7],[.032,26.,.7]])
    signal=np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
    flags=np.arange(len(nodes))%3==0
    core=np.arange(len(nodes))<15
    flags &= ~core
    data=signal+flags[:,None]*np.array([.001,.002])
    fit=fit_scene(data,np.full_like(data,.0005),response,nodes,None,p,np.ones(len(nodes),int),core,[0.,0.,.7,0.],.262**2,profile_rows=flags)
    assert fit["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(fit["parameters"],p,rtol=1e-5,atol=1e-8)
    np.testing.assert_allclose(fit["nuisance_support_nMgy"],flags.sum()*np.array([.001,.002]),atol=1e-9)
    np.testing.assert_allclose(fit["galaxy_support_nMgy"]+fit["compact_support_nMgy"]+fit["nuisance_support_nMgy"]+fit["residual_signed_nMgy"],fit["observed_support_nMgy"],atol=1e-9)
    return True


def run_scene06e(out,previous,source,groups,counts,core,nodes,response,models,data,formal,scales,skies,start,node,area,xy,jac,kernels):
    if out["support_sha256"]!=previous["support_sha256"] or source!=previous["candidate_source"]:
        raise ValueError("Frozen scene identity differs")
    for k in ("group_keys","counts"):
        np.testing.assert_array_equal(out[k],previous[k])
    for k,v in (("raw_mean_nMgy_pix",data),("formal_mean_variance",formal)):
        np.testing.assert_allclose(v,previous[k],rtol=1e-10,atol=1e-12)
    for key in ("compact_response","scales","skies"):
        for k,v in out[key].items():
            np.testing.assert_allclose(v,previous[key][k],rtol=1e-10,atol=1e-12)
    out["scene06e_self_test_pass"]=scene06e_self_test()
    # Profile only outer catalogue strata; never profile the central fine groups.
    profile=(~core)&(out["group_keys"][:,3]==1)
    morphology={}
    for name,n in (("elliptical_exp",1.),("elliptical_dev",4.)):
        qa,images=finite_elliptical_template(groups.shape,*xy,jac,source,n,kernels)
        morphology[name]=qa
        if images is None:
            continue
        template=np.column_stack([group_mean(v,groups,counts) for v in images])
        qa["observed_mass"]=counts@template
        models[name]=template
        out["compact_response"][name]=template
    results={};replays=0
    for name,template in models.items():
        for policy,sig in scales.items():
            for sky,off in skies.items():
                for prof in (False,True):
                    key=name+":"+policy+":"+sky
                    fit=fit_scene(data-off,sig,response,nodes,template,start,counts,core,node,area,
                                  profile_rows=profile if prof else None)
                    if not prof and key in previous["target_fits"]:
                        old=previous["target_fits"][key]
                        if fit["status"]!=old["status"]:
                            raise ValueError("P7a status changed: "+key)
                        for k in ("parameters","compact_flux_nMgy","galaxy_AB","objective"):
                            np.testing.assert_allclose(fit[k],old[k],rtol=2e-5,atol=2e-6)
                        replays+=1
                    expected=fit["galaxy_support_nMgy"]+fit["compact_support_nMgy"]+fit["residual_signed_nMgy"]
                    if prof:
                        expected+=fit["nuisance_support_nMgy"]
                    np.testing.assert_allclose(expected,fit["observed_support_nMgy"],rtol=1e-10,atol=1e-9)
                    results[key+":"+("outer_profile" if prof else "symmetric")]=fit
    if replays!=18:
        raise ValueError("P7a fit census differs")
    # Four contiguous core-group folds, only one fixed scale/sky recipe.
    # Prediction on excluded groups never profiles their residuals.
    yy,xx=np.indices(groups.shape)
    gx=group_mean(xx,groups,counts);gy=group_mean(yy,groups,counts)
    quadrant=(gx>=xy[0]).astype(int)+2*(gy>=xy[1]).astype(int)
    sig=scales["coherent_floor"];d=data-skies["constant_3fwhm_120"]
    holdout={}
    for name,template in models.items():
        for prof in (False,True):
            rows=[]
            for q in range(4):
                test=core&(quadrant==q);train=~test
                row=dict(quadrant=q,n_test_groups=int(test.sum()),n_test_pixels=int(counts[test].sum()),test_group_indices=np.flatnonzero(test))
                rows.append(row)
                if test.sum()<12:
                    row["status"]="BLOCKED_CORE_SUPPORT"
                    continue
                f=fit_scene(d[train],sig[train],[v[train] for v in response],nodes,
                            None if template is None else template[train],start,counts[train],core[train],node,area,
                            profile_rows=profile[train] if prof else None)
                row["fit"]=f;row["status"]=f["status"]
                if f["status"]!="DIAGNOSTIC_NOT_ADOPTED":
                    continue
                gal=np.column_stack([response[j][test]@sersic_intensity(nodes,*f["parameters"][j]) for j in range(2)])
                comp=0. if template is None else template[test]*f["compact_flux_nMgy"]
                resid=d[test]-gal-comp
                row.update(heldout_signed_residual_nMgy=counts[test]@resid,
                           heldout_abs_group_residual_nMgy=counts[test]@abs(resid),
                           heldout_standardized_rms=np.sqrt(np.mean((resid/sig[test])**2,axis=0)))
            holdout[name+":"+("outer_profile" if prof else "symmetric")]=rows
    out.update(scene06e_status="DIAGNOSTIC_NOT_ADOPTED",baseline_replay_pass=True,n_baseline_replays=replays,
               scene06e_policy="P7a frozen geometry/PSF/support; finite catalogue-shaped elliptical n=1/n=4 models, quadrature checked, no observed-support normalization. Same two conditional scales and three fixed skies; outer catalogue-stratum positive profiling only, central fine groups symmetric. Four spatial core-group folds at fixed coherent-floor/constant sky, no independent validation or model selection. No membership, calibrated covariance or sky adoption.",
               morphology=morphology,profile_group_indices=np.flatnonzero(profile),target_fits=results,core_holdout=holdout,
               n_target_fits=len(results),n_core_holdout_attempts=sum(map(len,holdout.values())),
               science_adopted=False,independent_validation=False)


# SKY-07a: jointly fitted galaxy and external native background blocks.
TARGET_SCENE_SHA="82f0f8be1f9305823f48456606c13bfea2a77e155cae4445806ccbeacf70f467"


def sky_native_blocks(root,sc,kernels,node,entries,*,geometry_operators=False):
    """Replay P2.0 sky blocks and build exact finite-PSF diffuse responses.

    Use owned pixels on both bricks, never interpolate measurements.
    Extend the analytic model grid only, beyond the measurement window.
    """
    from benchmark_bk5n_scene_sky import BRICKS, BOUNDS, OUTER, blocks as archived_blocks
    from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
    from lsbpipe.survey import named_bit
    from scipy.spatial import Delaunay, QhullError
    result={}
    for b in FIT_BANDS:
        row=sc["bands"][b]
        if row["status"]!="SCREENING_COMPLETE_NOT_ADOPTED":
            raise ValueError("Frozen sky screening incomplete")
        fwhm=float(row["reference_fwhm_arcsec"])
        catalog=[]
        for brick in BRICKS:
            frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b)
            cat=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=brick,frame=frame,include_nonprimary=True)
            rel=Path(cat.source_path).relative_to(root).as_posix()
            if cat.source_sha256!=entries[rel]["sha256"]:
                raise ValueError("Sky catalogue identity differs")
            catalog.extend(cat.rows)
            del frame,cat
        cra=np.array([v["ra_deg"] for v in catalog]);cdec=np.array([v["dec_deg"] for v in catalog])
        sizes=np.array([max(0.,float(v["shape_r_arcsec"] or 0.)) for v in catalog])
        records=[];pieces=[]
        for brick in BRICKS:
            frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b)
            for k,digest in frame.source_evidence["local_hashes"].items():
                rel=Path(frame.source_evidence["files"][k]).relative_to(root).as_posix()
                if digest!=entries[rel]["sha256"]:
                    raise ValueError("Sky quartet identity differs")
            br=row["bricks"][brick]
            if frame.native_grid_fingerprint!=br["native_grid"]:
                raise ValueError("Sky native grid differs")
            x0,y0,x1,y1=br["window_xyxy"];sl=np.s_[y0:y1,x0:x1]
            data=frame.image_nMgy[sl];iv=frame.invvar_nMgy2[sl]
            w=frame.wcs;scale=float(np.sqrt(frame.local_pixel_area_arcsec2))
            yy,xx=np.mgrid[y0:y1,x0:x1]
            ra,dec=w.all_pix2world(xx,yy,0);east,north=offsets(ra,dec)
            r=np.hypot(east,north)
            lo,hi=BOUNDS[brick]
            safe=frame.valid[sl]&~frame.mask_reasons["NPRIMARY"][sl]&(ra>=lo)&(ra<hi)&(dec>=68.125)&(dec<68.375)
            for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
                safe &= ~named_bit(frame.maskbits[sl],flag)
            cx,cy=w.all_world2pix(cra,cdec,0)
            safe &= ~circle_union(safe.shape,np.column_stack((cx-x0,cy-y0)),np.maximum(3*fwhm,3*sizes)/scale)
            safe &= (r>=120.)&(r<=OUTER)
            old=next(t for t in br["trials"] if t["mask_fwhm"]==3 and t["guard_arcsec"]==120.)
            if (native_boolean_mask_sha256(safe)!=old["safe_sha256"] or int(safe.sum())!=old["safe_pixels"]):
                raise ValueError("Frozen sky mask differs")
            rr=archived_blocks(data,safe,east,north,brick)
            if len(rr)!=old["n_blocks"]:
                raise ValueError("Frozen sky block census differs")
            groups=np.full(safe.shape,-1,int)
            counts=[]
            for j,rec in enumerate(rr):
                y,x=rec["tile_y_pix"],rec["tile_x_pix"]
                box=np.s_[y:y+TILE,x:x+TILE];m=safe[box]
                if int(m.sum())!=rec["n"] or np.any(groups[box][m]>=0):
                    raise ValueError("Sky group count or overlap")
                groups[box][m]=j;counts.append(rec["n"])
            counts=np.asarray(counts,int)
            if len(counts):
                values=group_mean(data,groups,counts)
                var=group_mean(np.divide(1.,iv,out=np.zeros_like(iv,dtype=float),where=iv>0),groups,counts)/counts
                np.testing.assert_allclose(values,[v["mean_nMgy_pix"] for v in rr],rtol=1e-10,atol=1e-12)
                if np.any(~np.isfinite(var)) or np.any(var<=0):
                    raise ValueError("Invalid sky formal variance")
                # Bound model support, including pixels outside the crop.
                pad=max(np.array(kernels[b].shape)//2)+2
                yp,xp=np.mgrid[y0-pad:y1+pad,x0-pad:x1+pad]
                rap,decp=w.all_pix2world(xp,yp,0);ep,np_=offsets(rap,decp)
                rad,_=ellipse(ep,np_,node)
                padded=np.pad(groups,int(pad),constant_values=-1)
                nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
                response=response_matrix(rad,nodes,padded,counts,kernels[b])
                # Direct FFT independent check of the sky response.
                v=sersic_intensity(nodes,.02,30.,.8)
                direct=fftconvolve(np.interp(rad,nodes,v),kernels[b],mode="same")
                np.testing.assert_allclose(response@v,group_mean(direct,padded,counts),rtol=1e-10,atol=1e-12)
                piece=dict(nodes=nodes,response=response,variance=var)
                if geometry_operators:
                    op=native_geometry_adjoint(padded,counts,kernels[b],ep,np_)
                    np.testing.assert_allclose(variable_geometry_prediction(op,[.02,30.,.8],node),
                                               response@v,rtol=1e-10,atol=1e-12)
                    piece["geometry_operator"]=op
                pieces.append(piece)
            records.extend(rr)
            del frame,data,iv,groups,safe
        prior=next(t for t in row["pooled_trials"] if t["mask_fwhm"]==3 and t["guard_arcsec"]==120.)
        if len(records)!=len(prior["blocks"]):
            raise ValueError("Pooled sky block count differs")
        for a,b0 in zip(records,prior["blocks"]):
            for k in ("brick","tile_x_pix","tile_y_pix","quadrant","n"):
                if a[k]!=b0[k]:
                    raise ValueError("Pooled sky block identity differs")
            for k in ("x_pix","y_pix","mean_nMgy_pix","median_nMgy_pix","design"):
                np.testing.assert_allclose(a[k],b0[k],rtol=1e-10,atol=1e-12)
        if not pieces:
            raise ValueError("No frozen sky groups")
        nodes=max((p["nodes"] for p in pieces),key=len)
        for p in pieces:
            np.testing.assert_array_equal(nodes[:len(p["nodes"])],p["nodes"])
        resp=np.concatenate([np.pad(p["response"],((0,0),(0,len(nodes)-len(p["nodes"])))) for p in pieces])
        X=np.array([v["design"][:3] for v in records])
        q=np.array([v["quadrant"] for v in records])
        # Entire circumscribed 100 arcsec target disk must be inside
        # the full external training hull. Folds report their own hull.
        angle=np.arange(32)*2*np.pi/32
        disk=np.column_stack((np.cos(angle),np.sin(angle)))/np.cos(np.pi/32)
        try:
            hull_ok=bool(np.all(Delaunay(X[:,1:]).find_simplex(disk)>=0))
        except QhullError:
            hull_ok=False
        result[b]=dict(records=records,nodes=nodes,response=resp,
                       variance=np.concatenate([p["variance"] for p in pieces]),
                       data=np.array([v["mean_nMgy_pix"] for v in records]),
                       design=X,quadrant=q,full_target_hull=hull_ok)
        if geometry_operators:
            result[b]["geometry_operators"]=[p["geometry_operator"] for p in pieces]
    return result


def joint_sky_fit(data,sigma,response,nodes,template,start,counts,core,node,area,
                  X,sky,noise,degree,profile,omit=None,*,target_separable=False,include_external_galaxy=True,
                  geometry_operators=None,geometry_start=None):
    """Conditional shared sky, finite galaxy, central source, outer nuisance.

    Target loss stays joint gr soft-L1. External blocks are single-band,
    with matching scalar soft-L1 loss and conditional coherent floor.
    No calibrated likelihood, sky prior or claimed independence.
    """
    from benchmark_bk5n_robust_scale import transformed
    k=1 if degree=="constant" else 3
    if degree not in ("constant","plane"):
        raise ValueError("Invalid sky model")
    X=X[:,:k]
    training=[]
    for j,b in enumerate(FIT_BANDS):
        t=sky[b];train=np.ones(len(t["data"]),bool) if omit is None else t["quadrant"]!=omit
        design=t["design"][train,:k]
        if (train.sum()<max(12,3*k) or np.linalg.matrix_rank(design)!=k or
                np.linalg.cond(design)>1e5 or not t["full_target_hull"]):
            return dict(status="BLOCKED_EXTERNAL_SKY_SUPPORT")
        sig=np.sqrt(t["variance"]+noise[j]**2)
        training.append((t,train,sig))
    if profile.shape!=(len(data),) or np.any(profile&core):
        raise ValueError("Invalid sky profile support")
    # Scale sky coefficients by the fixed target coherent scale.
    units=np.maximum(noise,1e-8)
    has=template is not None
    ncomp=2 if has else 0
    base=6+ncomp
    end=base+2*k
    free=geometry_operators is not None
    node=np.asarray(node,float)
    if free and (len(geometry_operators)!=2 or not .25<node[2]<.95 or
                 not include_external_galaxy or any("geometry_operators" not in t for t,_,_ in training)):
        raise ValueError("Invalid joint geometry operators")
    lo=np.r_[np.log([.0001,5.,.35]*2),[0.]*ncomp,[-np.inf]*(2*k),
             [-15.,-15.,.25,-90.] if free else []]
    hi=np.r_[np.log([2.,120.,4.]*2),[100.]*ncomp,[np.inf]*(2*k),
             [15.,15.,.95,90.] if free else []]
    def geometry(z):
        return np.array([node[0]+z[end],node[1]+z[end+1],z[end+2],node[3]+z[end+3]]) if free else node
    coeff=np.zeros((2,k))
    for j,(t,m,sig) in enumerate(training):
        coeff[j]=np.linalg.lstsq(t["design"][m,:k],t["data"][m],rcond=None)[0]/units[j]
    def parts(z):
        p=np.exp(z[:6].reshape(2,3))
        c=z[base:end].reshape(2,k)*units[:,None]
        gn=geometry(z)
        gal=np.column_stack([variable_geometry_prediction(geometry_operators[j],p[j],gn) if free else
                             response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
        comp=template*z[6:base] if has else np.zeros_like(gal)
        bg=X@c.T
        res=data-gal-comp-bg
        nuisance=np.zeros_like(res);nuisance[profile]=np.maximum(res[profile],0.)
        ext=[]
        for j,(t,m,sig) in enumerate(training):
            if free:
                g=np.concatenate([variable_geometry_prediction(op,p[j],gn) for op in t["geometry_operators"]])
            else:
                g=t["response"]@sersic_intensity(t["nodes"],*p[j]) if include_external_galaxy else np.zeros(len(t["data"]))
            b=t["design"][:,:k]@c[j]
            ext.append((g,b,t["data"]-g-b))
        return p,c,gal,comp,bg,nuisance,res-nuisance,ext
    def objective(z):
        *_,res,ext=parts(z)
        v=[(transformed(-res,sigma,2*sigma) if target_separable else joint_transform(-res/sigma)).ravel()]
        for (t,m,sig),(_,_,r) in zip(training,ext):
            v.append(transformed(-r[m],sig[m],2*sig[m]))
        return np.concatenate(v)
    trials=[]
    if free:
        g0=np.array([0.,0.,node[2],0.])
        if geometry_start is None:
            g1=np.array([3.,-3.,max(.3,node[2]-.07),12.])
        else:
            gn=np.asarray(geometry_start,float)
            g1=np.array([gn[0]-node[0],gn[1]-node[1],gn[2],(gn[3]-node[3]+90)%180-90])
        for a0,shift in ((5.,g0),(5.,g1)):
            z0=np.r_[np.log(start).ravel(),[a0]*ncomp,coeff.ravel(),shift]
            z0=np.minimum(np.maximum(z0,lo+1e-8),hi-1e-8)
            trials.append(least_squares(objective,z0,bounds=(lo,hi),x_scale="jac",max_nfev=300,
                                        ftol=1e-8,xtol=1e-8,gtol=1e-8))
    else:
        for a0 in ((.1,5.,20.) if has else (0.,)):
            z0=np.r_[np.log(start).ravel(),[a0]*ncomp,coeff.ravel()]
            trials.append(least_squares(objective,z0,bounds=(lo,hi),max_nfev=300,
                                        ftol=1e-8,xtol=1e-8,gtol=1e-8))
    f=min(trials,key=lambda v:v.cost)
    p,c,gal,comp,bg,nuisance,res,ext=parts(f.x)
    norm=np.linalg.norm(f.jac,axis=0)
    J=f.jac/np.where(norm>0,norm,1.)
    singular=np.linalg.svd(J,compute_uv=False)
    rank=int(np.linalg.matrix_rank(J))
    boundary=bool(np.any(f.active_mask[:6]) or np.any(np.minimum(f.x[:6]-lo[:6],hi[:6]-f.x[:6])<1e-5) or
                  (has and np.any(100-f.x[6:base]<1e-5)) or
                  (free and np.any((np.minimum(f.x[end:]-lo[end:],hi[end:]-f.x[end:])<1e-5)|(f.active_mask[end:]!=0))))
    gn=geometry(f.x)
    flux=np.array([total(*v,gn[2],area) for v in p])
    obs=counts@data
    sums=[counts@v for v in (gal,comp,bg,nuisance,res)]
    np.testing.assert_allclose(sum(sums),obs,rtol=1e-10,atol=1e-9)
    ext_rows={}
    for j,b in enumerate(FIT_BANDS):
        t,m,sig=training[j];g,bg_ext,r=ext[j]
        test=~m
        ext_rows[b]=dict(n_train=int(m.sum()),n_test=int(test.sum()),
                         galaxy_mean_nMgy_pix=g,sky_mean_nMgy_pix=bg_ext,residual_nMgy_pix=r,
                         training_indices=np.flatnonzero(m),test_indices=np.flatnonzero(test),
                         train_mae=float(np.mean(abs(r[m]))),
                         test_mae=float(np.mean(abs(r[test]))) if test.any() else None,
                         test_signed_mean=float(np.mean(r[test])) if test.any() else None,
                         test_standardized_rms=float(np.sqrt(np.mean((r[test]/sig[test])**2))) if test.any() else None)
    result=dict(status="DIAGNOSTIC_NOT_ADOPTED" if f.success and rank==len(f.x) and not boundary else "BLOCKED_FIT",
                success=bool(f.success),boundary=boundary,jacobian_rank=rank,n_parameters=len(f.x),
                scaled_condition=float(singular[0]/singular[-1]) if singular[-1]>0 else None,
                scaled_singular_values=singular,parameters=p,sky_coefficients_nMgy_pix=c,
                compact_flux_nMgy=f.x[6:base] if has else [0.,0.],
                galaxy_total_nMgy=flux,galaxy_AB=22.5-2.5*np.log10(flux),
                objective=float(2*f.cost),all_start_objectives=[float(2*v.cost) for v in trials],
                observed_support_nMgy=obs,galaxy_support_nMgy=sums[0],compact_support_nMgy=sums[1],
                sky_support_nMgy=sums[2],nuisance_support_nMgy=sums[3],residual_signed_nMgy=sums[4],
                target_sky_mean_nMgy_pix=bg,target_galaxy_mean_nMgy_pix=gal,target_compact_mean_nMgy_pix=comp,
                target_nuisance_mean_nMgy_pix=nuisance,target_residual_nMgy_pix=res,external=ext_rows)
    if free:
        result.update(geometry_node=gn,
                      geometry_delta=[gn[0]-node[0],gn[1]-node[1],gn[2]-node[2],(gn[3]-node[3]+90)%180-90],
                      all_start_success=[bool(v.success) for v in trials],nfev=f.nfev,
                      active_or_near_bounds=(np.minimum(f.x-lo,hi-f.x)<1e-5)|(f.active_mask!=0))
    return result


def sky07_self_test():
    nodes=np.arange(0.,201.)
    p=np.array([[.018,26.,.7],[.032,26.,.7]])
    R=np.eye(len(nodes))
    X=np.column_stack((np.ones(100),np.linspace(-.8,.8,100),np.sin(np.arange(100))))
    c=np.array([[.0002,.00003,-.00004],[-.0001,.00004,.00005]])
    g=np.column_stack([R[:100]@sersic_intensity(nodes,*v) for v in p])
    d=g+X@c.T
    phi=np.arange(64)*2*np.pi/64
    E=np.column_stack((np.ones(64),1.6*np.cos(phi),1.6*np.sin(phi)))
    q=(E[:,1]>=0).astype(int)+2*(E[:,2]>=0).astype(int)
    sky={}
    for j,b in enumerate(FIT_BANDS):
        rr=R[120:184]
        sky[b]=dict(data=rr@sersic_intensity(nodes,*p[j])+E@c[j],
                    variance=np.full(64,1e-10),design=E,quadrant=q,nodes=nodes,response=rr,full_target_hull=True)
    for omit in (None,0):
        fit=joint_sky_fit(d,np.full_like(d,.0005),[R[:100]]*2,nodes,None,p,
                          np.ones(100,int),np.zeros(100,bool),[0.,0.,.7,0.],.262**2,
                          X,sky,np.full(2,.0005),"plane",np.zeros(100,bool),omit=omit)
        if fit["status"]!="DIAGNOSTIC_NOT_ADOPTED":
            raise RuntimeError("Synthetic joint sky blocked")
        np.testing.assert_allclose(fit["parameters"],p,rtol=1e-5,atol=1e-8)
        np.testing.assert_allclose(fit["sky_coefficients_nMgy_pix"],c,rtol=1e-5,atol=1e-9)
    return True


def run_sky07(out,previous,root,sc,kernels,node,entries,groups,counts,core,nodes,response,data,formal,scales,start,area,east,north,noise):
    if out["support_sha256"]!=previous["support_sha256"] or out["candidate_source"]!=previous["candidate_source"]:
        raise ValueError("Frozen target scene identity differs")
    for k in ("group_keys","counts"):
        np.testing.assert_array_equal(out[k],previous[k])
    for k,v in (("raw_mean_nMgy_pix",data),("formal_mean_variance",formal)):
        np.testing.assert_allclose(v,previous[k],rtol=1e-10,atol=1e-12)
    for name in ("compact_response","scales","skies"):
        for k,v in out[name].items():
            np.testing.assert_allclose(v,previous[name][k],rtol=1e-10,atol=1e-12)
    out["sky07_self_test_pass"]=sky07_self_test()
    sky=sky_native_blocks(root,sc,kernels,node,entries)
    X=np.column_stack((np.ones(len(counts)),group_mean(east,groups,counts)/100.,group_mean(north,groups,counts)/100.))
    profile=(~core)&(out["group_keys"][:,3]==1)
    np.testing.assert_array_equal(np.flatnonzero(profile),previous["profile_group_indices"])
    out["sky07_external"]={b:{k:v for k,v in t.items() if k not in ("response","nodes")} for b,t in sky.items()}
    out["sky07_target_design"]=X
    out["compact_response"].update({k:np.asarray(previous["compact_response"][k]) for k in ("elliptical_exp","elliptical_dev")})
    results={}
    for name in ("elliptical_exp","elliptical_dev"):
        template=out["compact_response"][name]
        for prof in (False,True):
            mask=profile if prof else np.zeros(len(counts),bool)
            for degree in ("constant","plane"):
                key=name+":"+("outer_profile" if prof else "symmetric")+":"+degree
                rows={}
                for omit in (None,0,1,2,3):
                    tag="full" if omit is None else str(omit)
                    rows[tag]=joint_sky_fit(data,scales["coherent_floor"],response,nodes,template,start,counts,core,
                                            node,area,X,sky,noise,degree,mask,omit=omit)
                    print("SKY-07a",key,tag,rows[tag]["status"],flush=True)
                results[key]=rows
    out.update(sky07_status="DIAGNOSTIC_NOT_ADOPTED",sky07_external_replay_pass=True,
               sky07_policy="Fixed P7a native target geometry, core PSF, frozen 06e EXP/DEV templates, coherent-floor scale and symmetric/outer-profile losses. Exact P2.0 3FWHM guard120-210 external sky blocks on two owned bricks, diffuse forward model convolved on analytically padded grid; same common constant/plane sky on both bricks in nMgy/pix. Compact finite support lies inside protected region. Full and four external quadrant exclusions, not independent data, same conditional scale for target and sky. No upstream transfer, calibrated likelihood, sky adoption or estimator selection.",
               sky07_fits=results,n_sky07_attempts=sum(len(v) for v in results.values()),
               independent_validation=False)


# GEOM-08a: geometry-independent native adjoint on frozen target support.
JOINT_SKY_PARENT_SHA="29961788bdc3cf7f4bcb7b698a7914bf56e16e4b1b95ec57e31ad4c1e606dd0a"
SKY_RECOVERY_PARENT_SHA="095bdc7ab499592700515b5c03e5673a894c6fa7bd3d006bad0f26f38405335f"


def native_geometry_adjoint(groups,counts,kernel,east,north):
    """Sparse exact group-mean operator on the sampled, unconvolved model.

    Construct once, independently of the galaxy geometry. No interpolation
    of data, mask changes, or filling of unobserved pixels.
    """
    from scipy.ndimage import find_objects
    from scipy.sparse import csr_matrix
    groups=np.asarray(groups);counts=np.asarray(counts)
    if (groups.ndim!=2 or east.shape!=groups.shape or north.shape!=groups.shape or
            not np.isfinite(east).all() or not np.isfinite(north).all() or
            np.any(counts<=0) or not np.array_equal(np.bincount(groups[groups>=0],minlength=len(counts)),counts)):
        raise ValueError("Invalid native geometry support")
    ny,nx=groups.shape;hy,hx=np.array(kernel.shape)//2
    indices=[];values=[];ptr=[0]
    for j,sl in enumerate(find_objects(groups+1,max_label=len(counts))):
        if sl is None:
            raise ValueError("Empty group")
        sy,sx=sl;ya,yb=sy.start,sy.stop;xa,xb=sx.start,sx.stop
        ly,ry=max(0,ya-hy),min(ny,yb+hy);lx,rx=max(0,xa-hx),min(nx,xb+hx)
        a=np.zeros((ry-ly,rx-lx))
        a[ya-ly:yb-ly,xa-lx:xb-lx]=groups[sl]==j
        adj=fftconvolve(a,kernel[::-1,::-1],mode="same")
        if adj.min()<-1e-10:
            raise ValueError("Negative native adjoint")
        adj=np.maximum(adj,0.)/counts[j]
        np.testing.assert_allclose(adj.sum(),1.,rtol=1e-10,atol=1e-10)
        y,x=np.nonzero(adj>0)
        indices.append((y+ly)*nx+x+lx)
        values.append(adj[y,x]);ptr.append(ptr[-1]+len(x))
    pix,inv=np.unique(np.concatenate(indices),return_inverse=True)
    A=csr_matrix((np.concatenate(values),inv,np.asarray(ptr)),shape=(len(counts),len(pix)))
    np.testing.assert_allclose(np.asarray(A.sum(axis=1)).ravel(),1.,rtol=1e-10,atol=1e-10)
    return A,east.ravel()[pix],north.ravel()[pix]


def variable_geometry_prediction(operator,pars,node):
    A,east,north=operator
    x=east-node[0];y=north-node[1];pa=np.deg2rad(node[3])
    rad=np.hypot(x*np.sin(pa)+y*np.cos(pa),(x*np.cos(pa)-y*np.sin(pa))/node[2])
    # Exactly the frozen 0.25 arcsec sampled radial interpolation, but
    # recomputed at every geometry. The model grid, not the data, changes.
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    return A@np.interp(rad,nodes,sersic_intensity(nodes,*pars))


def fit_variable_geometry(data,sigma,operators,template,start,node,counts,profile,area,free,*,separable=False):
    """Conditional target-only refit with fixed archived background."""
    node=np.asarray(node,float);start=np.asarray(start,float)
    has=template is not None
    base=8 if has else 6
    if not (.25<node[2]<.95) or (has and template.shape!=data.shape) or profile.shape!=(len(data),):
        raise ValueError("Unexpected geometry fit contract")
    # Optimize centroid offsets relative to the frozen node, in arcsec.
    # PA is a relative angle with one complete 180-degree interval.
    # q and centroid bounds are diagnostic, not population priors.
    lo=np.r_[np.log([.0001,5.,.35]*2),[0.,0.] if has else [],[-15.,-15.,.25,-90.] if free else []]
    hi=np.r_[np.log([2.,120.,4.]*2),[100.,100.] if has else [],[15.,15.,.95,90.] if free else []]
    def parts(z):
        p=np.exp(z[:6].reshape(2,3))
        g=np.array([node[0]+z[base],node[1]+z[base+1],z[base+2],node[3]+z[base+3]]) if free else node
        gal=np.column_stack([variable_geometry_prediction(operators[j],p[j],g) for j in range(2)])
        comp=template*z[6:8] if has else np.zeros_like(gal)
        residual=data-gal-comp
        nuisance=np.zeros_like(residual);nuisance[profile]=np.maximum(residual[profile],0.)
        return p,g,gal,comp,nuisance,residual-nuisance
    def objective(z):
        *_,r=parts(z)
        if separable:
            from benchmark_bk5n_robust_scale import transformed
            return transformed(-r,sigma,2*sigma).ravel()
        return joint_transform(-r/sigma).ravel()
    initial=np.r_[np.log(start[:6]),start[6:8] if has else []]
    starts=([0.,0.,node[2],0.],[4.,-4.,max(.3,node[2]-.1),15.],
            [-4.,4.,min(.9,node[2]+.1),-15.]) if free else ([],)
    candidates=[]
    for shift in starts:
        z=np.r_[initial,shift]
        z=np.minimum(np.maximum(z,lo+1e-8),hi-1e-8)
        f=least_squares(objective,z,bounds=(lo,hi),x_scale="jac",max_nfev=250,
                        ftol=1e-8,xtol=1e-8,gtol=1e-8)
        candidates.append(f)
    f=min(candidates,key=lambda v:v.cost)
    p,g,gal,comp,nuisance,r=parts(f.x)
    norm=np.linalg.norm(f.jac,axis=0)
    J=f.jac/np.where(norm>0,norm,1.)
    singular=np.linalg.svd(J,compute_uv=False)
    rank=int(np.linalg.matrix_rank(J))
    close=(np.minimum(f.x-lo,hi-f.x)<1e-5)|(f.active_mask!=0)
    # Zero compact amplitude is permitted; upper bound is not.
    # PA at either seam is flagged rather than interpreted as physical bound.
    boundary=bool(close[:6].any() or (has and np.any(100-f.x[6:8]<1e-5)) or (free and close[base:].any()))
    flux=np.array([total(*v,g[2],area) for v in p])
    obs=counts@data
    sums=[counts@v for v in (gal,comp,nuisance,r)]
    np.testing.assert_allclose(sum(sums),obs,rtol=1e-10,atol=1e-9)
    return dict(status="DIAGNOSTIC_NOT_ADOPTED" if f.success and rank==len(f.x) and not boundary else "BLOCKED_FIT",
                success=bool(f.success),boundary=boundary,active_or_near_bounds=close,
                jacobian_rank=rank,n_parameters=len(f.x),nfev=f.nfev,
                scaled_condition=float(singular[0]/singular[-1]) if singular[-1]>0 else None,
                scaled_singular_values=singular,geometry_node=g,
                geometry_delta=[g[0]-node[0],g[1]-node[1],g[2]-node[2],(g[3]-node[3]+90)%180-90],
                parameters=p,compact_flux_nMgy=f.x[6:8] if has else [0.,0.],galaxy_total_nMgy=flux,
                galaxy_AB=22.5-2.5*np.log10(flux),objective=float(2*f.cost),
                all_start_objectives=[float(2*v.cost) for v in candidates],
                all_start_success=[bool(v.success) for v in candidates],
                observed_support_nMgy=obs,galaxy_support_nMgy=sums[0],compact_support_nMgy=sums[1],
                nuisance_support_nMgy=sums[2],residual_signed_nMgy=sums[3],
                galaxy_mean_nMgy_pix=gal,compact_mean_nMgy_pix=comp,
                nuisance_mean_nMgy_pix=nuisance,residual_nMgy_pix=r)


def geom08_self_test():
    yy,xx=np.indices((61,63),dtype=float)
    e=(xx-31)*.8;n=(yy-30)*.8
    use=(np.hypot(e,n)<17)&((xx+yy)%7!=0)
    # Fine groups everywhere for a manageable, noncircular synthetic grid.
    _,groups,counts=make_groups(use,use,np.zeros_like(use),(0,0))
    k=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    op=native_geometry_adjoint(groups,counts,k,e,n)
    node=np.array([1.3,-.9,.61,33.])
    rad,_=ellipse(e,n,node)
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    p=np.array([[.018,12.,.7],[.032,12.,.7]])
    for v in p:
        direct=fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*v)),k,mode="same")
        np.testing.assert_allclose(variable_geometry_prediction(op,v,node),group_mean(direct,groups,counts),rtol=1e-10,atol=1e-12)
    im=np.zeros_like(e);im[30,32]=1.
    t=group_mean(fftconvolve(im,k,mode="same"),groups,counts)
    template=np.column_stack((t,t));amp=np.array([.02,.04])
    data=np.column_stack([variable_geometry_prediction(op,v,node) for v in p])+template*amp
    fit=fit_variable_geometry(data,np.full_like(data,.0005),[op,op],template,
                              np.r_[p.ravel(),amp],[0.,0.,.7,20.],counts,
                              np.zeros(len(counts),bool),.8**2,True)
    if fit["status"]!="DIAGNOSTIC_NOT_ADOPTED":
        raise RuntimeError("Synthetic free geometry blocked")
    np.testing.assert_allclose(fit["geometry_node"],node,rtol=1e-4,atol=1e-4)
    np.testing.assert_allclose(fit["parameters"],p,rtol=1e-4,atol=1e-7)
    np.testing.assert_allclose(fit["compact_flux_nMgy"],amp,rtol=1e-4,atol=1e-7)
    return True


def run_geom08(out,previous,scene,groups,counts,core,nodes,response,data,formal,scales,node,area,east,north,kernels):
    for old in (previous,scene):
        if out["support_sha256"]!=old["support_sha256"] or out["candidate_source"]!=old["candidate_source"]:
            raise ValueError("Frozen geometry scene identity differs")
        for k in ("group_keys","counts"):
            np.testing.assert_array_equal(out[k],old[k])
        for k,v in (("raw_mean_nMgy_pix",data),("formal_mean_variance",formal)):
            np.testing.assert_allclose(v,old[k],rtol=1e-10,atol=1e-12)
        for k,v in out["scales"].items():
            np.testing.assert_allclose(v,old["scales"][k],rtol=1e-10,atol=1e-12)
    out["geom08_self_test_pass"]=geom08_self_test()
    operators=[native_geometry_adjoint(groups,counts,kernels[b],east,north) for b in FIT_BANDS]
    X=np.column_stack((np.ones(len(counts)),group_mean(east,groups,counts)/100.,group_mean(north,groups,counts)/100.))
    np.testing.assert_allclose(X,previous["sky07_target_design"],rtol=1e-10,atol=1e-12)
    profile=(~core)&(out["group_keys"][:,3]==1)
    np.testing.assert_array_equal(np.flatnonzero(profile),scene["profile_group_indices"])
    out["compact_response"].update({k:np.asarray(previous["compact_response"][k]) for k in ("elliptical_exp","elliptical_dev")})
    results={};max_error=0.
    for key,rows in previous["sky07_fits"].items():
        name,prof,degree=key.split(":")
        old=rows["full"]
        if old["status"]!="DIAGNOSTIC_NOT_ADOPTED":
            raise ValueError("Frozen full sky fit blocked")
        p=np.asarray(old["parameters"]);coeff=np.asarray(old["sky_coefficients_nMgy_pix"])
        template=out["compact_response"][name]
        np.testing.assert_allclose(template,scene["compact_response"][name],rtol=1e-10,atol=1e-12)
        bg=X[:,:coeff.shape[1]]@coeff.T
        np.testing.assert_allclose(bg,old["target_sky_mean_nMgy_pix"],rtol=1e-10,atol=1e-12)
        for j in range(2):
            new=variable_geometry_prediction(operators[j],p[j],node)
            ref=response[j]@sersic_intensity(nodes,*p[j])
            np.testing.assert_allclose(new,ref,rtol=1e-10,atol=1e-12)
            np.testing.assert_allclose(new,np.asarray(old["target_galaxy_mean_nMgy_pix"])[:,j],rtol=1e-10,atol=1e-12)
            max_error=max(max_error,float(np.max(abs(new-ref))))
        mask=profile if prof=="outer_profile" else np.zeros(len(counts),bool)
        start=np.r_[p.ravel(),old["compact_flux_nMgy"]]
        fits={}
        for free in (False,True):
            mode="free" if free else "fixed"
            fits[mode]=fit_variable_geometry(data-bg,scales["coherent_floor"],operators,template,start,node,counts,mask,area,free)
            print("GEOM-08a",key,mode,fits[mode]["status"],flush=True)
        a,b=fits["fixed"],fits["free"]
        if a["status"]==b["status"]=="DIAGNOSTIC_NOT_ADOPTED":
            dm=np.asarray(b["galaxy_AB"])-a["galaxy_AB"]
            fits["paired"]=dict(delta_magnitude=dm,delta_color_gr=float(dm[0]-dm[1]),
                                relative_re_change=np.asarray(b["parameters"])[:,1]/np.asarray(a["parameters"])[:,1]-1.,
                                delta_n=np.asarray(b["parameters"])[:,2]-np.asarray(a["parameters"])[:,2],
                                delta_objective=b["objective"]-a["objective"])
        results[key]=dict(fixed_sky_coefficients_nMgy_pix=coeff,**fits)
    if len(results)!=8:
        raise ValueError("Unexpected geometry recipe census")
    out.update(geom08_status="DIAGNOSTIC_NOT_ADOPTED",geom08_baseline_response_pass=True,
               geom08_max_forward_error=max_error,geom08_reference_node=node,
               geom08_adjoint=[dict(n_active_model_pixels=op[0].shape[1],nnz=op[0].nnz) for op in operators],
               geom08_fits=results,n_geom08_attempts=16,
               geom08_policy="Fixed P7a observed support/groups, finite core PSF, SCENE-06e EXP/DEV compact templates and eight full SKY-07a fitted background planes/constants fixed. Geometry-independent sparse native adjoint; same sampled 0.25 arcsec radial interpolation, no data resampling. Target-only fixed and shared-free gr geometry refits with same loss and coherent-floor scale. Bounds centroid +/-15 arcsec, q .25-.95, PA relative +/-90 deg; three starts for free fit. Geometry is constant across radius and shared between bands; no remasking, joint sky reoptimization, calibrated covariance, source membership, independent validation or science adoption.",
               independent_validation=False)


# GEOM-08c: release geometry and residual sky simultaneously.
GEOM08A_SHA="b6c1fef87188d3095c743cf5f4a2d6635d3cdc6a27e3b88dad072160c1ff23c8"
GEOM08B_SHA="49a09cbbd59767ec5a04dfe490b8005f64798d8899e63449b63b6245c0c4a39d"


def geom08c_self_test():
    yy,xx=np.indices((91,93),dtype=float)
    e=(xx-46)*1.5;n=(yy-45)*1.5
    rr=np.hypot(e,n)
    k=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    true=np.array([1.3,-.9,.61,33.]);node=np.array([0.,0.,.7,20.])
    p=np.array([[.018,12.,.7],[.032,12.,.7]])
    use=rr<22
    _,groups,counts=make_groups(use,use,np.zeros_like(use),(0,0))
    op=native_geometry_adjoint(groups,counts,k,e,n)
    gal=np.column_stack([variable_geometry_prediction(op,v,true) for v in p])
    X=np.column_stack((np.ones(len(counts)),group_mean(e,groups,counts)/100.,group_mean(n,groups,counts)/100.))
    c=np.array([[.0002,.00003,-.00004],[-.0001,.00004,.00005]])
    safe=(rr>38)&(rr<58)
    # Use small exact 4px groups for the sky, not a few coarse 64px groups.
    _,sg,scount=make_groups(safe,safe,np.zeros_like(safe),(0,0))
    sop=native_geometry_adjoint(sg,scount,k,e,n)
    E=np.column_stack((np.ones(len(scount)),group_mean(e,sg,scount)/100.,group_mean(n,sg,scount)/100.))
    quad=(E[:,1]>=0).astype(int)+2*(E[:,2]>=0).astype(int)
    sky={}
    for j,b in enumerate(FIT_BANDS):
        sky[b]=dict(data=variable_geometry_prediction(sop,p[j],true)+E@c[j],
                    variance=np.full(len(E),1e-10),design=E,quadrant=quad,
                    full_target_hull=True,geometry_operators=[sop])
    fit=joint_sky_fit(gal+X@c.T,np.full_like(gal,.0005),None,None,None,p,counts,
                      np.zeros(len(counts),bool),node,1.5**2,X,sky,np.full(2,.0005),
                      "plane",np.zeros(len(counts),bool),geometry_operators=[op,op])
    if fit["status"]!="DIAGNOSTIC_NOT_ADOPTED":
        raise RuntimeError("Synthetic joint geometry/sky blocked")
    np.testing.assert_allclose(fit["geometry_node"],true,rtol=1e-4,atol=1e-4)
    np.testing.assert_allclose(fit["parameters"],p,rtol=1e-4,atol=1e-7)
    np.testing.assert_allclose(fit["sky_coefficients_nMgy_pix"],c,rtol=1e-4,atol=1e-9)
    return True


def run_geom08c(out,previous,geom,scene,root,sc,kernels,node,entries,groups,counts,core,nodes,response,
                 data,formal,scales,area,east,north,noise):
    for old in (previous,geom,scene):
        if out["support_sha256"]!=old["support_sha256"] or out["candidate_source"]!=old["candidate_source"]:
            raise ValueError("Frozen joint geometry identity differs")
        for key in ("group_keys","counts"):
            np.testing.assert_array_equal(out[key],old[key])
        for key,value in (("raw_mean_nMgy_pix",data),("formal_mean_variance",formal)):
            np.testing.assert_allclose(value,old[key],rtol=1e-10,atol=1e-12)
        for key,value in scales.items():
            np.testing.assert_allclose(value,old["scales"][key],rtol=1e-10,atol=1e-12)
    out["geom08c_self_test_pass"]=geom08c_self_test()
    ops=[native_geometry_adjoint(groups,counts,kernels[b],east,north) for b in FIT_BANDS]
    sky=sky_native_blocks(root,sc,kernels,node,entries,geometry_operators=True)
    X=np.column_stack((np.ones(len(counts)),group_mean(east,groups,counts)/100.,group_mean(north,groups,counts)/100.))
    np.testing.assert_allclose(X,previous["sky07_target_design"],rtol=1e-10,atol=1e-12)
    profile=(~core)&(out["group_keys"][:,3]==1)
    np.testing.assert_array_equal(np.flatnonzero(profile),scene["profile_group_indices"])
    for b in FIT_BANDS:
        t=sky[b];old=previous["sky07_external"][b]
        if len(t["records"])!=len(old["records"]) or t["full_target_hull"]!=old["full_target_hull"]:
            raise ValueError("External sky census differs")
        for a,r in zip(t["records"],old["records"]):
            for key in ("brick","tile_x_pix","tile_y_pix","quadrant","n"):
                if a[key]!=r[key]:
                    raise ValueError("External group identity differs")
            for key in ("x_pix","y_pix","mean_nMgy_pix","median_nMgy_pix","design"):
                np.testing.assert_allclose(a[key],r[key],rtol=1e-10,atol=1e-12)
        for key in ("variance","data","design","quadrant"):
            np.testing.assert_allclose(t[key],old[key],rtol=1e-10,atol=1e-12)
    out["sky07_external"]={b:{k:v for k,v in t.items() if k not in ("response","nodes","geometry_operators")} for b,t in sky.items()}
    out["sky07_target_design"]=X
    out["compact_response"].update({k:np.asarray(previous["compact_response"][k]) for k in ("elliptical_exp","elliptical_dev")})
    results={}
    for key,rows in previous["sky07_fits"].items():
        name,prof,degree=key.split(":")
        mask=profile if prof=="outer_profile" else np.zeros(len(counts),bool)
        template=out["compact_response"][name]
        for old in (geom,scene):
            np.testing.assert_allclose(template,old["compact_response"][name],rtol=1e-10,atol=1e-12)
        # Compare all full recipes; held-out quadrants for the two DEV
        # outer-profile background models only, fixed before running.
        tags=["full"]+([str(q) for q in range(4)] if name=="elliptical_dev" and prof=="outer_profile" else [])
        results[key]={}
        for tag in tags:
            old=rows[tag]
            if old["status"]!="DIAGNOSTIC_NOT_ADOPTED":
                raise ValueError("Archived fixed geometry reference blocked")
            p=np.asarray(old["parameters"])
            for j,b in enumerate(FIT_BANDS):
                new=variable_geometry_prediction(ops[j],p[j],node)
                np.testing.assert_allclose(new,np.asarray(old["target_galaxy_mean_nMgy_pix"])[:,j],rtol=1e-10,atol=1e-12)
                new=np.concatenate([variable_geometry_prediction(op,p[j],node) for op in sky[b]["geometry_operators"]])
                np.testing.assert_allclose(new,old["external"][b]["galaxy_mean_nMgy_pix"],rtol=1e-10,atol=1e-12)
            # Heldout fits use only their own fixed-geometry training fit,
            # never the full-data geometry estimate as a starting point.
            gs=geom["geom08_fits"][key]["free"]["geometry_node"] if tag=="full" else None
            fit=joint_sky_fit(data,scales["coherent_floor"],response,nodes,template,p,counts,core,node,area,
                               X,sky,noise,degree,mask,omit=None if tag=="full" else int(tag),
                               geometry_operators=ops,geometry_start=gs)
            rec=dict(fit=fit,reference_fixed_geometry_objective=old["objective"])
            results[key][tag]=rec
            if fit["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                dm=np.asarray(fit["galaxy_AB"])-old["galaxy_AB"]
                rec.update(delta_magnitude_vs_fixed_geometry=dm,delta_color_gr_vs_fixed_geometry=float(dm[0]-dm[1]),
                           delta_sky_coefficients_vs_fixed_geometry=np.asarray(fit["sky_coefficients_nMgy_pix"])-old["sky_coefficients_nMgy_pix"],
                           delta_objective_vs_fixed_geometry=fit["objective"]-old["objective"])
                if tag=="full":
                    gf=geom["geom08_fits"][key]["free"]
                    rec["delta_magnitude_vs_fixed_sky"]=np.asarray(fit["galaxy_AB"])-gf["galaxy_AB"]
                    dg=np.asarray(fit["geometry_node"])-gf["geometry_node"];dg[3]=(dg[3]+90)%180-90
                    rec["delta_geometry_vs_fixed_sky"]=dg
                else:
                    rec["heldout_test_mae_change"]={b:fit["external"][b]["test_mae"]-old["external"][b]["test_mae"] for b in FIT_BANDS}
            print("GEOM-08c",key,tag,fit["status"],flush=True)
    if len(results)!=8 or sum(map(len,results.values()))!=16:
        raise ValueError("Joint geometry census differs")
    out.update(geom08c_status="DIAGNOSTIC_NOT_ADOPTED",geom08c_response_replay_pass=True,
               geom08c_fits=results,n_geom08c_attempts=16,geom08c_reference_node=node,
               geom08c_policy="Frozen P7a target support, 06e finite EXP/DEV, 07a external native sky measurements and conditional losses/scales. Geometry-independent adjoints for target and both external bricks; joint shared gr centroid/q/PA, diffuse parameters, compact amplitude and constant/plane sky. Eight full recipes, two DEV outer-profile recipes with four omitted external quadrants each. Same bounds as 08a, two geometry starts; heldout starts use only corresponding 07a training fit and fixed perturbation. No remasking, cross-brick offset, independent calibration or adopted photometry.",
               independent_validation=False)


# STRUCT-09a: conditional radial structure, shared fixed geometry, external sky.
GEOM08C_SHA="a4d35acfa24e6f4ac2f2849a580be80c07f52fcb13db9d0471843bd66503fb11"
STRUCT_OUTER_RE=(50.,80.)


def radialize_adjoint(operator,node,*,nested=None):
    """Exact 0.25 arcsec interpolation matrix for one frozen geometry."""
    from scipy.sparse import csr_matrix
    A,e,n=operator
    rad=ellipse(e,n,node)[0] if nested is None else nested.radius(e,n)
    step=.25
    nodes=np.arange(0,np.ceil(rad.max()/step)*step+step*1.004,step)
    r=rad/step;lo=np.floor(r).astype(int);alpha=r-lo
    i=np.arange(len(rad))
    P=csr_matrix((np.r_[1-alpha,alpha],(np.r_[i,i],np.r_[lo,lo+1])),
                 shape=(len(rad),len(nodes)))
    R=(A@P).toarray()
    np.testing.assert_allclose(R.sum(axis=1),1.,rtol=1e-10,atol=1e-10)
    return nodes,R


def structure_basis(nodes,outer_re,q,area):
    if outer_re is None:
        return np.zeros_like(nodes)
    return sersic_intensity(nodes,1./total(1.,outer_re,1.,q,area),outer_re,1.)


def fit_structure(data,sigma,target,template,counts,profile,catalogue,external,noise,node,area,
                  start,outer_re,train):
    """Single Sersic or Sersic plus fixed-Re exponential, joint constant sky.

    The additional amplitude is a nonnegative analytic total flux, not
    a membership claim. Geometry, masks and PSF are fixed. External
    predictions contain both diffuse components.
    """
    from benchmark_bk5n_robust_scale import transformed
    has=outer_re is not None
    train=np.asarray(train,bool)
    catalogue=np.asarray(catalogue,bool)
    if (train.shape!=(len(data),) or train.sum()<24 or template.shape!=data.shape or
            profile.shape!=train.shape or catalogue.shape!=train.shape or np.any(profile&~catalogue)):
        raise ValueError("Invalid structure training support")
    if any(not t["full_target_hull"] for t in external):
        return dict(status="BLOCKED_EXTERNAL_SKY_SUPPORT")
    units=np.maximum(np.asarray(noise),1e-8)
    outer=np.column_stack([R@structure_basis(nodes,outer_re,node[2],area) for nodes,R in target])
    outer_ext=[np.concatenate([R@structure_basis(nodes,outer_re,node[2],area) for nodes,R in t["radial"]])
               for t in external]
    ext_sigma=[np.sqrt(t["variance"]+noise[j]**2) for j,t in enumerate(external)]
    lo=np.r_[np.log([.0001,5.,.35]*2),0.,0.,[-np.inf]*2,[0.,0.] if has else []]
    hi=np.r_[np.log([2.,120.,4.]*2),100.,100.,[np.inf]*2,[1000.,1000.] if has else []]
    def parts(z):
        p=np.exp(z[:6].reshape(2,3))
        amp=z[10:12] if has else np.zeros(2)
        sky=z[8:10]*units
        inner=np.column_stack([R@sersic_intensity(nodes,*p[j]) for j,(nodes,R) in enumerate(target)])
        halo=outer*amp
        compact=template*z[6:8]
        residual=data-inner-halo-compact-sky
        nuisance=np.zeros_like(residual)
        active=profile&train
        nuisance[active]=np.maximum(residual[active],0.)
        ext=[]
        for j,t in enumerate(external):
            gi=np.concatenate([R@sersic_intensity(nodes,*p[j]) for nodes,R in t["radial"]])
            gh=outer_ext[j]*amp[j]
            ext.append((gi,gh,t["data"]-gi-gh-sky[j]))
        return p,amp,sky,inner,halo,compact,nuisance,residual-nuisance,ext
    def objective(z):
        *_,r,ext=parts(z)
        v=[joint_transform(-r[train]/sigma[train]).ravel()]
        for j,(_,_,r) in enumerate(ext):
            v.append(transformed(-r,ext_sigma[j],2*ext_sigma[j]))
        return np.concatenate(v)
    initial=np.r_[np.log(np.asarray(start["parameters"])).ravel(),start["compact_flux_nMgy"],
                  np.asarray(start["sky_coefficients_nMgy_pix"]).ravel()/units]
    trials=[]
    for fraction in ((0.,.10,.30) if has else (0.,)):
        flux=np.asarray([total(*v,node[2],area) for v in start["parameters"]])
        z0=np.r_[initial,flux*fraction if has else []]
        z0=np.minimum(np.maximum(z0,lo+1e-10),hi-1e-10)
        trials.append(least_squares(objective,z0,bounds=(lo,hi),x_scale="jac",
                                    max_nfev=300,ftol=1e-9,xtol=1e-9,gtol=1e-9))
    f=min(trials,key=lambda v:v.cost)
    p,amp,sky,inner,halo,compact,nuisance,r,ext=parts(f.x)
    norm=np.linalg.norm(f.jac,axis=0)
    J=f.jac/np.where(norm>0,norm,1.)
    singular=np.linalg.svd(J,compute_uv=False)
    rank=int(np.linalg.matrix_rank(J))
    boundary=bool(np.any(f.active_mask[:6]) or np.any(np.minimum(f.x[:6]-lo[:6],hi[:6]-f.x[:6])<1e-5)
                  or np.any(100-f.x[6:8]<1e-5) or (has and np.any(1000-amp<1e-5)))
    # Zero outer amplitude is permitted (nested null). Rank is conditional
    # on the chosen outer scale, not evidence that a halo is detected.
    good=f.success and rank==len(f.x) and not boundary
    flux=np.array([total(*v,node[2],area) for v in p])
    obs=counts@data
    sums=[counts@v for v in (inner,halo,compact,np.broadcast_to(sky,data.shape),nuisance,r)]
    np.testing.assert_allclose(sum(sums),obs,rtol=1e-10,atol=1e-9)
    # On withheld rows nuisance is identically zero, by construction.
    test=~train
    scores={}
    for name,m in (("all",test),("complement",test&~catalogue),("catalogue",test&catalogue)):
        scores[name]=dict(n_groups=int(m.sum()),n_pixels=int(counts[m].sum()),
            mean_abs_standardized=np.mean(abs(r[m]/sigma[m]),axis=0) if m.any() else None,
            rms_standardized=np.sqrt(np.mean((r[m]/sigma[m])**2,axis=0)) if m.any() else None,
            signed_flux_nMgy=counts[m]@r[m] if m.any() else None)
    # Intrinsic model cumulative and differential colour, not measured
    # surface brightness; preserve separate inner and outer terms.
    radii=np.array([5.,10.,20.,30.,40.,50.,60.,75.,100.,120.,150.,200.])
    intensity=np.column_stack([sersic_intensity(radii,*p[j]) for j in range(2)])
    intensity+=structure_basis(radii,outer_re,node[2],area)[:,None]*amp
    enclosed=np.column_stack([flux[j]*gammainc(2*p[j,2],gammaincinv(2*p[j,2],.5)*(radii/p[j,1])**(1/p[j,2])) for j in range(2)])
    if has:
        enclosed+=gammainc(2.,gammaincinv(2.,.5)*radii/outer_re)[:,None]*amp
    return dict(status="DIAGNOSTIC_NOT_ADOPTED" if good else "BLOCKED_FIT",
                success=bool(f.success),boundary=boundary,jacobian_rank=rank,n_parameters=len(f.x),
                scaled_condition=float(singular[0]/singular[-1]) if singular[-1]>0 else None,
                scaled_singular_values=singular,parameters=p,outer_re_arcsec=outer_re,
                outer_flux_nMgy=amp,outer_fraction=amp/(flux+amp),outer_near_zero=amp<1e-5,
                compact_flux_nMgy=f.x[6:8],sky_coefficients_nMgy_pix=sky[:,None],
                inner_total_nMgy=flux,galaxy_total_nMgy=flux+amp,galaxy_AB=22.5-2.5*np.log10(flux+amp),
                objective=float(2*f.cost),all_start_objectives=[float(2*v.cost) for v in trials],
                all_start_success=[bool(v.success) for v in trials],
                training_indices=np.flatnonzero(train),test_indices=np.flatnonzero(test),heldout=scores,
                observed_support_nMgy=obs,inner_support_nMgy=sums[0],outer_support_nMgy=sums[1],
                compact_support_nMgy=sums[2],sky_support_nMgy=sums[3],nuisance_support_nMgy=sums[4],
                residual_signed_nMgy=sums[5],inner_mean_nMgy_pix=inner,outer_mean_nMgy_pix=halo,
                compact_mean_nMgy_pix=compact,nuisance_mean_nMgy_pix=nuisance,residual_nMgy_pix=r,
                external={b:dict(inner_mean_nMgy_pix=v[0],outer_mean_nMgy_pix=v[1],residual_nMgy_pix=v[2])
                          for b,v in zip(FIT_BANDS,ext)},
                intrinsic_profile=dict(radius_arcsec=radii,intensity_nMgy_pix=intensity,
                    color_gr=-2.5*np.log10(intensity[:,0]/intensity[:,1]),
                    enclosed_flux_nMgy=enclosed,enclosed_fraction=enclosed/(flux+amp)))


def structure09_self_test():
    # Analytic oracle: finite observed radial sampling, known nonzero outer
    # component and affine-free constant background. No PSF/mask adoption.
    nodes=np.arange(0.,201.,.25)
    R=np.eye(len(nodes))
    ti=np.arange(0,320,4);si=np.arange(440,780,8)
    target=[(nodes,R[ti])]*2
    node=np.array([0.,0.,.67,0.]);area=.262**2
    p=np.array([[.018,22.,.7],[.032,22.,.7]])
    amp=np.array([15.,25.]);compact=np.array([1.,2.]);sky=np.array([.0001,-.0001])
    template=np.zeros((len(ti),2));template[2]=.01
    outer=structure_basis(nodes,50.,node[2],area)
    data=np.column_stack([R[ti]@sersic_intensity(nodes,*p[j]) for j in range(2)])+outer[ti,None]*amp+template*compact+sky
    ext=[dict(radial=[(nodes,R[si])],data=R[si]@sersic_intensity(nodes,*p[j])+outer[si]*amp[j]+sky[j],
              variance=np.full(len(si),1e-10),full_target_hull=True) for j in range(2)]
    start=dict(parameters=p,compact_flux_nMgy=compact,sky_coefficients_nMgy_pix=sky[:,None])
    fit=fit_structure(data,np.full_like(data,.0005),target,template,np.ones(len(ti),int),
                      np.zeros(len(ti),bool),np.zeros(len(ti),bool),ext,np.full(2,.0005),
                      node,area,start,50.,np.ones(len(ti),bool))
    assert fit["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(fit["outer_flux_nMgy"],amp,rtol=1e-4,atol=1e-5)
    np.testing.assert_allclose(fit["parameters"],p,rtol=1e-4,atol=1e-7)
    np.testing.assert_allclose(fit["sky_coefficients_nMgy_pix"],sky[:,None],rtol=1e-4,atol=1e-9)
    return True


def run_structure09(out,previous,sky_previous,scene,root,sc,kernels,node,entries,groups,counts,core,
                    data,formal,scales,area,east,north,noise):
    for old in (previous,sky_previous,scene):
        for key in ("support_sha256","candidate_source","group_keys","counts"):
            np.testing.assert_equal(out[key],old[key])
        for key,value in (("raw_mean_nMgy_pix",data),("formal_mean_variance",formal)):
            np.testing.assert_allclose(value,old[key],rtol=1e-10,atol=1e-12)
        for key,value in scales.items():
            np.testing.assert_allclose(value,old["scales"][key],rtol=1e-10,atol=1e-12)
    out["structure09_self_test_pass"]=structure09_self_test()
    ops=[native_geometry_adjoint(groups,counts,kernels[b],east,north) for b in FIT_BANDS]
    external=sky_native_blocks(root,sc,kernels,node,entries,geometry_operators=True)
    for b in FIT_BANDS:
        for key in ("records","data","design","variance","quadrant","full_target_hull"):
            np.testing.assert_equal(clean(external[b][key]),previous["sky07_external"][b][key])
    out["sky07_external"]={b:{k:v for k,v in t.items() if k not in ("response","nodes","geometry_operators")} for b,t in external.items()}
    out["compact_response"].update({k:np.asarray(previous["compact_response"][k]) for k in ("elliptical_exp","elliptical_dev")})
    gx=group_mean(east,groups,counts);gy=group_mean(north,groups,counts)
    # Freeze quadrant labels to original anchor, before radial fitting.
    quadrant=(gx>=0).astype(int)+2*(gy>=0).astype(int)
    profile=(~core)&(out["group_keys"][:,3]==1)
    np.testing.assert_array_equal(np.flatnonzero(profile),scene["profile_group_indices"])
    out["structure09_quadrant"]=quadrant
    results={}
    for key,rows in previous["geom08c_fits"].items():
        name,prof,degree=key.split(":")
        if degree!="constant":
            continue
        old=rows["full"]["fit"]
        if old["status"]!="DIAGNOSTIC_NOT_ADOPTED":
            raise ValueError("Frozen structural reference blocked")
        g=np.asarray(old["geometry_node"]);template=out["compact_response"][name]
        np.testing.assert_allclose(template,scene["compact_response"][name],rtol=1e-10,atol=1e-12)
        target=[radialize_adjoint(op,g) for op in ops]
        ext=[]
        for j,b in enumerate(FIT_BANDS):
            t=dict(external[b])
            t["radial"]=[radialize_adjoint(op,g) for op in t["geometry_operators"]]
            ext.append(t)
            p=old["parameters"][j]
            nodes,R=target[j]
            np.testing.assert_allclose(R@sersic_intensity(nodes,*p),np.asarray(old["target_galaxy_mean_nMgy_pix"])[:,j],rtol=1e-10,atol=1e-12)
            np.testing.assert_allclose(np.concatenate([R@sersic_intensity(nodes,*p) for nodes,R in t["radial"]]),
                                       old["external"][b]["galaxy_mean_nMgy_pix"],rtol=1e-10,atol=1e-12)
        mask=profile if prof=="outer_profile" else np.zeros(len(counts),bool)
        fits={}
        for tag in ("full","0","1","2","3"):
            train=np.ones(len(counts),bool) if tag=="full" else quadrant!=int(tag)
            # Fold starts are generic, not fitted on excluded target data.
            start=old if tag=="full" else dict(parameters=[[.015,45.,1.],[.028,45.,1.]],
                     compact_flux_nMgy=[5.,5.],sky_coefficients_nMgy_pix=[[0.],[0.]])
            fits[tag]={}
            for outer_re in (None,*STRUCT_OUTER_RE):
                label="single" if outer_re is None else "outer_"+str(int(outer_re))
                fit=fit_structure(data,scales["coherent_floor"],target,template,counts,mask,
                                  profile,ext,noise,g,area,start,outer_re,train)
                fits[tag][label]=fit
                print("STRUCT-09a",key,tag,label,fit["status"],flush=True)
            a=fits[tag]["single"]
            if tag=="full" and a["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                np.testing.assert_allclose(a["objective"],old["objective"],rtol=1e-7,atol=1e-5)
            for label in ("outer_50","outer_80"):
                b=fits[tag][label]
                if a["status"]==b["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                    b["delta_magnitude_vs_single"]=np.asarray(b["galaxy_AB"])-a["galaxy_AB"]
                    b["delta_objective_vs_single"]=b["objective"]-a["objective"]
        results[key]=dict(geometry_node=g,reference_objective=old["objective"],fits=fits)
    if len(results)!=4 or sum(len(v) for q in results.values() for v in q["fits"].values())!=60:
        raise ValueError("Structural experiment census differs")
    out.update(structure09_status="DIAGNOSTIC_NOT_ADOPTED",structure09_fits=results,n_structure09_attempts=60,
               structure09_policy="Four constant-sky GEOM-08c recipes, fixed full-data geometry and finite compact templates; same target and external native response, conditional weights and losses. Single Sersic versus additional nonnegative fixed Re=50 or 80 arcsec exponential, independent band fluxes; jointly refit constant sky. Full and four target-anchor quadrant omissions; external blocks retained, nuisance never profiled in omitted rows. Conditional holdout because geometry was estimated using full target. Intrinsic cumulative profiles are model-only, no measured tail restoration. No halo detection, independent validation or science adoption.",
               independent_validation=False)


# STRUCT-09b: certified nested isophote hypotheses on unchanged native support.
STRUCT09A_SHA="92a9a5ccd6068e9e9f9808d3d40851da773684c37eaf3d439b2399c8f494c81d"
ISOPHOTE_HYPOTHESES=(("constant",0.,0.),("q_minus",-.08,0.),("q_plus",.08,0.),
                     ("pa_minus",0.,-8.),("pa_plus",0.,8.))
ISOPHOTE_TRANSITION=(15.,65.)


def nested_hypothesis(node,dq,dpa):
    from lsbpipe.photometry.radial_models import EllipseNode,NestedEllipse
    inner=EllipseNode(*node)
    outer=EllipseNode(node[0],node[1],node[2]+dq,node[3]+dpa)
    return NestedEllipse(inner,outer,*ISOPHOTE_TRANSITION)


def nested_flux_bookkeeping(fit,nested,area):
    """Replace constant-q analytic totals by certified nested area integral.

    The optimizer uses the same radial intensity samples; profile scale is
    not necessarily the actual half-light radius when q varies.
    """
    from lsbpipe.photometry.radial_models import sersic_model_total
    if fit.get("outer_re_arcsec") is not None:
        raise ValueError("Nested test is single Sersic only")
    p=np.asarray(fit["parameters"])
    radii=np.asarray(fit["intrinsic_profile"]["radius_arcsec"])
    totals=[];half=[];enclosed=[]
    for v in p:
        args=(v[0]/area,v[1],v[2])
        q=sersic_model_total(nested,*args)
        totals.append(q["model_total"]);half.append(q["model_half_light_arcsec"])
        col=[]
        for r in radii:
            t=sersic_model_total(nested,*args,aperture_radius=float(r))
            np.testing.assert_allclose(t["intrinsic_enclosed_flux"]+t["intrinsic_outer_tail"],
                                       q["model_total"],rtol=1e-9,atol=1e-9)
            col.append(t["intrinsic_enclosed_flux"])
        enclosed.append(col)
    totals=np.asarray(totals);enclosed=np.asarray(enclosed).T
    fit.update(inner_total_nMgy=totals,galaxy_total_nMgy=totals,
               galaxy_AB=22.5-2.5*np.log10(totals),model_half_light_arcsec=half,
               profile_scale_arcsec=p[:,1])
    fit["intrinsic_profile"].update(enclosed_flux_nMgy=enclosed,enclosed_fraction=enclosed/totals)
    return fit


def isophote_self_test():
    from lsbpipe.photometry.radial_models import sersic_model_total
    yy,xx=np.indices((91,93),dtype=float)
    e=(xx-46)*1.6;n=(yy-45)*1.6
    use=(np.hypot(e,n)<45)&((xx+yy)%7!=0)
    _,groups,counts=make_groups(use,use,np.zeros_like(use),(0,0))
    k=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    op=native_geometry_adjoint(groups,counts,k,e,n)
    node=np.array([1.3,-.9,.67,33.]);p=np.array([.018,26.,.7]);area=1.6**2
    for name,dq,dpa in ISOPHOTE_HYPOTHESES:
        geom=nested_hypothesis(node,dq,dpa)
        nodes,R=radialize_adjoint(op,node,nested=None if name=="constant" else geom)
        rad=geom.radius(e,n)
        # Compare direct FFT using identical radial sampling, on complete
        # model grid. The operator never interpolates image measurements.
        direct=fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*p)),k,mode="same")
        np.testing.assert_allclose(R@sersic_intensity(nodes,*p),group_mean(direct,groups,counts),
                                   rtol=1e-10,atol=1e-12)
        z=sersic_model_total(geom,p[0]/area,p[1],p[2],aperture_radius=75.)
        np.testing.assert_allclose(z["intrinsic_enclosed_flux"]+z["intrinsic_outer_tail"],z["model_total"],rtol=1e-9)
        if dq==0.:
            np.testing.assert_allclose(z["model_total"],total(*p,node[2],area),rtol=1e-9)
            np.testing.assert_allclose(z["model_half_light_arcsec"],p[1],rtol=1e-9)
    return True


def run_isophote09(out,prior,previous,scene,root,sc,kernels,node,entries,groups,counts,core,
                   data,formal,scales,area,east,north,noise):
    for old in (prior,previous,scene):
        for key in ("support_sha256","candidate_source","group_keys","counts"):
            np.testing.assert_equal(out[key],old[key])
        for key,value in (("raw_mean_nMgy_pix",data),("formal_mean_variance",formal)):
            np.testing.assert_allclose(value,old[key],rtol=1e-10,atol=1e-12)
        for key,value in scales.items():
            np.testing.assert_allclose(value,old["scales"][key],rtol=1e-10,atol=1e-12)
    out["isophote09_self_test_pass"]=isophote_self_test()
    ops=[native_geometry_adjoint(groups,counts,kernels[b],east,north) for b in FIT_BANDS]
    external=sky_native_blocks(root,sc,kernels,node,entries,geometry_operators=True)
    for b in FIT_BANDS:
        for key in ("records","data","design","variance","quadrant","full_target_hull"):
            np.testing.assert_equal(clean(external[b][key]),prior["sky07_external"][b][key])
    out["sky07_external"]={b:{k:v for k,v in t.items() if k not in ("response","nodes","geometry_operators")}
                          for b,t in external.items()}
    out["compact_response"].update({k:np.asarray(prior["compact_response"][k]) for k in ("elliptical_exp","elliptical_dev")})
    gx=group_mean(east,groups,counts);gy=group_mean(north,groups,counts)
    quadrant=(gx>=0).astype(int)+2*(gy>=0).astype(int)
    np.testing.assert_array_equal(quadrant,prior["structure09_quadrant"])
    profile=(~core)&(out["group_keys"][:,3]==1)
    np.testing.assert_array_equal(np.flatnonzero(profile),scene["profile_group_indices"])
    out["structure09_quadrant"]=quadrant
    results={}
    # Both central morphologies; restrict to the same profiled estimator.
    # This is a fixed shape stress, not free fitting of radial geometry.
    for name in ("elliptical_exp","elliptical_dev"):
        key=name+":outer_profile:constant"
        archived=prior["structure09_fits"][key]
        g=np.asarray(archived["geometry_node"])
        full=previous["geom08c_fits"][key]["full"]["fit"]
        np.testing.assert_allclose(g,full["geometry_node"],rtol=0,atol=1e-12)
        template=out["compact_response"][name]
        np.testing.assert_allclose(template,scene["compact_response"][name],rtol=1e-10,atol=1e-12)
        recipes={}
        for label,dq,dpa in ISOPHOTE_HYPOTHESES:
            nested=nested_hypothesis(g,dq,dpa)
            shape=None if label=="constant" else nested
            target=[radialize_adjoint(op,g,nested=shape) for op in ops]
            ext=[]
            for b in FIT_BANDS:
                t=dict(external[b])
                t["radial"]=[radialize_adjoint(op,g,nested=shape) for op in t["geometry_operators"]]
                ext.append(t)
            rows={}
            for tag in ("full","0","1","2","3"):
                train=np.ones(len(counts),bool) if tag=="full" else quadrant!=int(tag)
                start=full if tag=="full" else dict(parameters=[[.015,45.,1.],[.028,45.,1.]],
                         compact_flux_nMgy=[5.,5.],sky_coefficients_nMgy_pix=[[0.],[0.]])
                fit=fit_structure(data,scales["coherent_floor"],target,template,counts,profile,profile,
                                  ext,noise,g,area,start,None,train)
                if fit["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                    if label=="constant":
                        old=archived["fits"][tag]["single"]
                        if old["status"]!="DIAGNOSTIC_NOT_ADOPTED":
                            raise ValueError("Archived constant isophote fit blocked")
                        for k in ("parameters","galaxy_AB","objective"):
                            np.testing.assert_allclose(fit[k],old[k],rtol=2e-6,atol=2e-6)
                    nested_flux_bookkeeping(fit,nested,area)
                    if label!="constant" and recipes["constant"]["fits"][tag]["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                        old=recipes["constant"]["fits"][tag]
                        fit.update(delta_magnitude_vs_constant=np.asarray(fit["galaxy_AB"])-old["galaxy_AB"],
                                   delta_objective_vs_constant=fit["objective"]-old["objective"])
                rows[tag]=fit
                print("STRUCT-09b",key,label,tag,fit["status"],flush=True)
            recipes[label]=dict(inner_node=g,outer_node=[g[0],g[1],g[2]+dq,g[3]+dpa],
                                transition_arcsec=ISOPHOTE_TRANSITION,fits=rows)
        results[key]=recipes
    if sum(len(r["fits"]) for q in results.values() for r in q.values())!=50:
        raise ValueError("Isophote experiment census differs")
    out.update(isophote09_status="DIAGNOSTIC_NOT_ADOPTED",isophote09_fits=results,n_isophote09_attempts=50,
               isophote09_policy="Fixed shared gr center; smoothstep nested ellipses between 15 and 65 arcsec, outer q shifted +/-0.08 or PA +/-8 degrees independently. Constant baseline and both central EXP/DEV, outer-profile, constant sky. Existing certified NestedEllipse and sersic_model_total, same native groups, exact radialized PSF response; reoptimize single Sersic, compact flux and sky, no extra halo. Full and four fixed target-quadrant omissions, geometry trained on full data, no independent validation. No free radial geometry, no adaptive support or science adoption.",
               independent_validation=False)


# STRUCT-09c: flexible sampled radial intensity, not an asymptotic estimator.
STRUCT09B_SHA="58f9cd19eaba451c69d11d20016099e737686607f3042f1b2b7fd24abbfd182f"
PROFILE_KNOTS=np.array([0.,5.,10.,20.,30.,40.,50.,60.,75.])
PROFILE_TAPERS=(90.,120.)
PROFILE_MODES=("signed","nonnegative","smooth")


def flexible_radial_basis(nodes,taper):
    """Piecewise-linear intrinsic intensity with explicit zero outer boundary."""
    knots=np.r_[PROFILE_KNOTS,taper]
    if taper<=PROFILE_KNOTS[-1]:
        raise ValueError("Invalid profile taper")
    return np.column_stack([np.interp(nodes,knots,v,left=v[0],right=0.)
                            for v in np.eye(len(knots))[:-1]])


def flexible_enclosed(intensity,q,area):
    """Exact integral of linear interpolant through each knot (signed)."""
    r=PROFILE_KNOTS
    intensity=np.asarray(intensity,float)
    if intensity.shape!=(len(r),2) or not np.isfinite(intensity).all() or not 0<q<=1 or area<=0:
        raise ValueError("Invalid flexible profile integral")
    dr=np.diff(r)
    # Integral r I(r) dr on each interval, exact for linear I.
    left=dr*(2*r[:-1]+r[1:])/6.
    right=dr*(r[:-1]+2*r[1:])/6.
    rings=2*np.pi*q/area*(left[:,None]*intensity[:-1]+right[:,None]*intensity[1:])
    return np.vstack((np.zeros((1,2)),np.cumsum(rings,axis=0)))


def flexible_profile_fit(data,sigma,target,template,counts,profile,external,noise,node,area,
                         taper,mode,train):
    """Conditional shape fit on same native groups, with signed residuals.

    Profile knots are intensities, not independent annular measurements.
    No galaxy total is returned. Nonnegative constraints and curvature
    penalty are optional, not silently imposed on signed measurements.
    """
    from benchmark_bk5n_robust_scale import transformed
    if mode not in PROFILE_MODES or taper not in PROFILE_TAPERS:
        raise ValueError("Unknown flexible profile hypothesis")
    train=np.asarray(train,bool)
    if train.shape!=(len(data),) or train.sum()<24 or profile.shape!=train.shape or template.shape!=data.shape:
        raise ValueError("Invalid flexible profile support")
    if any(not t["full_target_hull"] for t in external):
        return dict(status="BLOCKED_EXTERNAL_SKY_SUPPORT")
    K=len(PROFILE_KNOTS)
    # Units fixed for numerical scaling and a reproducible penalty, not a
    # calibrated prior. Curvature is the change in slope across knots.
    unit=.001
    target_B=[R@flexible_radial_basis(nodes,taper) for nodes,R in target]
    ext_B=[np.concatenate([R@flexible_radial_basis(nodes,taper) for nodes,R in t["radial"]])
           for t in external]
    ext_sigma=[np.sqrt(t["variance"]+noise[j]**2) for j,t in enumerate(external)]
    units=np.maximum(np.asarray(noise),1e-8)
    def parts(z):
        intensity=z[:2*K].reshape(2,K).T*unit
        compact=template*z[2*K:2*K+2]
        sky=z[2*K+2:]*units
        gal=np.column_stack([B@intensity[:,j] for j,B in enumerate(target_B)])
        raw=data-gal-compact-sky
        nuisance=np.zeros_like(raw)
        mask=profile&train
        nuisance[mask]=np.maximum(raw[mask],0.)
        ext_gal=[B@intensity[:,j] for j,B in enumerate(ext_B)]
        ext_res=[t["data"]-ext_gal[j]-sky[j] for j,t in enumerate(external)]
        return intensity,compact,sky,gal,raw,nuisance,raw-nuisance,ext_gal,ext_res
    def objective(z,regularize=True):
        intensity,_,_,_,_,_,r,_,ext=parts(z)
        v=[joint_transform(-r[train]/sigma[train]).ravel()]
        for j in range(2):
            v.append(transformed(-ext[j],ext_sigma[j],2*ext_sigma[j]))
        if mode=="smooth" and regularize:
            slopes=np.diff(intensity/unit,axis=0)/(np.diff(PROFILE_KNOTS)[:,None]/10.)
            v.append(np.diff(slopes,axis=0).ravel())
        return np.concatenate(v)
    lower=0. if mode!="signed" else -np.inf
    lo=np.r_[np.full(2*K,lower),0.,0.,-np.inf,-np.inf]
    hi=np.r_[np.full(2*K,np.inf),100.,100.,np.inf,np.inf]
    initial=np.r_[np.concatenate([sersic_intensity(PROFILE_KNOTS,*p)/unit for p in
                                 ([.015,45.,1.],[.028,45.,1.])]),5.,5.,0.,0.]
    f=least_squares(objective,initial,bounds=(lo,hi),x_scale="jac",max_nfev=300,
                    ftol=1e-9,xtol=1e-9,gtol=1e-9)
    intensity,compact,sky,gal,raw,nuisance,r,ext_gal,ext=parts(f.x)
    # Conditional data-only linear design, not penalized Hessian or
    # calibrated covariance. Rows suppressed by positive profiling have
    # zero derivative in that band. Exact zero ties are reported.
    diagnostics=[]
    for j in range(2):
        active=train&(~profile|(raw[:,j]<=0.))
        A=np.column_stack((target_B[j]*unit,template[:,j],np.full(len(data),units[j])))
        B=np.column_stack((ext_B[j]*unit,np.zeros(len(ext[j])),np.full(len(ext[j]),units[j])))
        D=np.vstack((A[active]/sigma[active,j,None],B/ext_sigma[j][:,None]))
        norm=np.linalg.norm(D,axis=0)
        J=D/np.where(norm>0,norm,1.)
        singular=np.linalg.svd(J,compute_uv=False)
        rank=int(np.linalg.matrix_rank(J))
        diagnostics.append(dict(rank=rank,n_columns=K+2,scaled_singular_values=singular,
                                scaled_condition=float(singular[0]/singular[-1]) if singular[-1]>0 else None,
                                active_target_rows=int(active.sum()),profile_zero_ties=int((train&profile&(raw[:,j]==0.)).sum()),
                                target_basis_weighted_column_norm=np.linalg.norm(A[active,:K]/sigma[active,j,None],axis=0),
                                external_basis_weighted_column_norm=np.linalg.norm(B[:,:K]/ext_sigma[j][:,None],axis=0)))
    status="DIAGNOSTIC_NOT_ADOPTED" if f.success and all(v["rank"]==K+2 for v in diagnostics) and not np.any(100-f.x[2*K:2*K+2]<1e-5) else "BLOCKED_FIT"
    sums=[counts@v for v in (gal,compact,np.broadcast_to(sky,data.shape),nuisance,r)]
    np.testing.assert_allclose(sum(sums),counts@data,rtol=1e-10,atol=1e-9)
    test=~train
    scores={}
    for name,m in (("all",test),("complement",test&~profile),("catalogue",test&profile)):
        scores[name]=dict(n_groups=int(m.sum()),n_pixels=int(counts[m].sum()),
                          mean_abs_standardized=np.mean(abs(r[m]/sigma[m]),axis=0) if m.any() else None,
                          rms_standardized=np.sqrt(np.mean((r[m]/sigma[m])**2,axis=0)) if m.any() else None,
                          signed_flux_nMgy=counts[m]@r[m] if m.any() else None)
    enclosed=flexible_enclosed(intensity,node[2],area)
    # Never form magnitudes/colours from nonpositive signed estimates.
    # Numerical floor only, not a significance or calibrated S/N gate.
    color=[float(-2.5*np.log10(g/r)) if g>1e-10 and r>1e-10 else None for g,r in intensity]
    mu=[[float(22.5-2.5*np.log10(v/area)) if v>1e-10 else None for v in row] for row in intensity]
    return dict(status=status,success=bool(f.success),nfev=f.nfev,mode=mode,taper_radius_arcsec=taper,
                knot_radius_arcsec=PROFILE_KNOTS,intensity_nMgy_pix=intensity,
                surface_brightness_AB_mag_arcsec2=mu,color_gr=color,
                model_enclosed_flux_nMgy=enclosed,knot_near_zero_or_negative=intensity<=1e-10,
                data_design=diagnostics,compact_flux_nMgy=f.x[2*K:2*K+2],sky_coefficients_nMgy_pix=sky[:,None],
                objective=float(2*f.cost),data_objective=float(np.sum(objective(f.x,False)**2)),
                training_indices=np.flatnonzero(train),test_indices=np.flatnonzero(test),heldout=scores,
                observed_support_nMgy=counts@data,galaxy_support_nMgy=sums[0],compact_support_nMgy=sums[1],
                sky_support_nMgy=sums[2],nuisance_support_nMgy=sums[3],residual_signed_nMgy=sums[4],
                galaxy_mean_nMgy_pix=gal,compact_mean_nMgy_pix=compact,
                nuisance_mean_nMgy_pix=nuisance,residual_nMgy_pix=r,
                external={b:dict(galaxy_mean_nMgy_pix=ext_gal[j],residual_nMgy_pix=ext[j])
                          for j,b in enumerate(FIT_BANDS)})


def flexible09_self_test():
    from scipy.integrate import quad
    node=np.array([0.,0.,.67,0.]);area=.262**2
    nodes=np.arange(0.,201.,.25)
    R=np.eye(len(nodes));ti=np.arange(0,320,4);si=np.arange(440,780,8)
    target=[(nodes,R[ti])]*2
    K=len(PROFILE_KNOTS)
    truth=np.column_stack((.02*np.exp(-PROFILE_KNOTS/22.),.032*np.exp(-PROFILE_KNOTS/22.)))
    B=flexible_radial_basis(nodes,120.)
    template=np.zeros((len(ti),2));template[2]=.01
    compact=np.array([1.,2.]);sky=np.array([.0001,-.0001])
    data=B[ti]@truth+template*compact+sky
    ext=[dict(radial=[(nodes,R[si])],data=B[si]@truth[:,j]+sky[j],
              variance=np.full(len(si),1e-10),full_target_hull=True) for j in range(2)]
    for mode in ("signed","nonnegative"):
        fit=flexible_profile_fit(data,np.full_like(data,.0005),target,template,np.ones(len(ti),int),
                                 np.zeros(len(ti),bool),ext,np.full(2,.0005),node,area,120.,mode,np.ones(len(ti),bool))
        assert fit["status"]=="DIAGNOSTIC_NOT_ADOPTED"
        np.testing.assert_allclose(fit["intensity_nMgy_pix"],truth,rtol=1e-5,atol=1e-9)
        np.testing.assert_allclose(fit["sky_coefficients_nMgy_pix"],sky[:,None],atol=1e-9)
        np.testing.assert_allclose(fit["compact_flux_nMgy"],compact,atol=1e-6)
    enclosed=flexible_enclosed(truth,node[2],area)
    for j in range(2):
        for i,r in enumerate(PROFILE_KNOTS[1:],1):
            v=quad(lambda x:x*np.interp(x,PROFILE_KNOTS,truth[:,j]),0,r,
                   points=PROFILE_KNOTS[1:i],epsabs=1e-10)[0]*2*np.pi*node[2]/area
            np.testing.assert_allclose(enclosed[i,j],v,rtol=1e-10,atol=1e-10)
    return True


def run_flexible09(out,prior,radial_prior,scene,root,sc,kernels,node,entries,groups,counts,core,
                   data,formal,scales,area,east,north,noise):
    for old in (prior,radial_prior,scene):
        for key in ("support_sha256","candidate_source","group_keys","counts"):
            np.testing.assert_equal(out[key],old[key])
        for key,value in (("raw_mean_nMgy_pix",data),("formal_mean_variance",formal)):
            np.testing.assert_allclose(value,old[key],rtol=1e-10,atol=1e-12)
        for key,value in scales.items():
            np.testing.assert_allclose(value,old["scales"][key],rtol=1e-10,atol=1e-12)
    out["flexible09_self_test_pass"]=flexible09_self_test()
    ops=[native_geometry_adjoint(groups,counts,kernels[b],east,north) for b in FIT_BANDS]
    external=sky_native_blocks(root,sc,kernels,node,entries,geometry_operators=True)
    for b in FIT_BANDS:
        for key in ("records","data","design","variance","quadrant","full_target_hull"):
            np.testing.assert_equal(clean(external[b][key]),prior["sky07_external"][b][key])
    out["sky07_external"]={b:{k:v for k,v in t.items() if k not in ("response","nodes","geometry_operators")}
                          for b,t in external.items()}
    out["compact_response"].update({k:np.asarray(prior["compact_response"][k]) for k in ("elliptical_exp","elliptical_dev")})
    gx=group_mean(east,groups,counts);gy=group_mean(north,groups,counts)
    quadrant=(gx>=0).astype(int)+2*(gy>=0).astype(int)
    np.testing.assert_array_equal(quadrant,prior["structure09_quadrant"])
    profile=(~core)&(out["group_keys"][:,3]==1)
    np.testing.assert_array_equal(np.flatnonzero(profile),scene["profile_group_indices"])
    out["structure09_quadrant"]=quadrant
    results={}
    for name in ("elliptical_exp","elliptical_dev"):
        key=name+":outer_profile:constant"
        archived=prior["isophote09_fits"][key]["constant"]
        g=np.asarray(archived["inner_node"])
        np.testing.assert_allclose(g,radial_prior["structure09_fits"][key]["geometry_node"],rtol=0,atol=1e-12)
        template=out["compact_response"][name]
        np.testing.assert_allclose(template,scene["compact_response"][name],rtol=1e-10,atol=1e-12)
        target=[radialize_adjoint(op,g) for op in ops]
        ext=[]
        for j,b in enumerate(FIT_BANDS):
            t=dict(external[b])
            t["radial"]=[radialize_adjoint(op,g) for op in t["geometry_operators"]]
            ext.append(t)
            p=archived["fits"]["full"]["parameters"][j]
            nodes,R=target[j]
            np.testing.assert_allclose(R@sersic_intensity(nodes,*p),
                                       np.asarray(archived["fits"]["full"]["inner_mean_nMgy_pix"])[:,j],rtol=1e-10,atol=1e-12)
        recipes={}
        for taper in PROFILE_TAPERS:
            for mode in PROFILE_MODES:
                label=str(int(taper))+":"+mode
                rows={}
                for tag in ("full","0","1","2","3"):
                    train=np.ones(len(counts),bool) if tag=="full" else quadrant!=int(tag)
                    fit=flexible_profile_fit(data,scales["coherent_floor"],target,template,counts,profile,
                                             ext,noise,g,area,taper,mode,train)
                    old=archived["fits"][tag]
                    if fit["status"]=="DIAGNOSTIC_NOT_ADOPTED" and old["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                        p=np.asarray(old["parameters"])
                        ref=np.column_stack([sersic_intensity(PROFILE_KNOTS,*v) for v in p])
                        ref_flux=np.column_stack([old["galaxy_total_nMgy"][j]*
                            gammainc(2*p[j,2],gammaincinv(2*p[j,2],.5)*(PROFILE_KNOTS/p[j,1])**(1/p[j,2])) for j in range(2)])
                        fit.update(reference_sersic_intensity_nMgy_pix=ref,reference_sersic_enclosed_nMgy=ref_flux,
                                   delta_enclosed_flux_nMgy=np.asarray(fit["model_enclosed_flux_nMgy"])-ref_flux,
                                   delta_data_objective_vs_sersic=fit["data_objective"]-old["objective"])
                    rows[tag]=fit
                    print("STRUCT-09c",key,label,tag,fit["status"],flush=True)
                recipes[label]=rows
        results[key]=dict(geometry_node=g,recipes=recipes)
    if sum(len(r) for q in results.values() for r in q["recipes"].values())!=60:
        raise ValueError("Flexible profile census differs")
    out.update(flexible09_status="DIAGNOSTIC_NOT_ADOPTED",flexible09_fits=results,n_flexible09_attempts=60,
               flexible09_policy="Fixed constant geometry and same native target/external groups, EXP/DEV compact templates, outer-positive profiling, joint constant sky. Nine piecewise-linear intrinsic intensity knots 0-75 arcsec; taper linearly to zero at 90 or 120 arcsec as explicit boundary hypotheses, not observed truncation. Signed/unpenalized, nonnegative/unpenalized, nonnegative with unit squared slope-change penalty (intensity unit .001 nMgy/pix, radial unit 10 arcsec). Data-only conditional design rank, retain signed residuals and blocked fits. Full plus four target quadrant exclusions; no profiling heldout rows, geometry full-data-trained. Report conditional intrinsic enclosed flux only through 75 arcsec, no asymptotic total, no calibrated covariance or science adoption.",
               independent_validation=False)


# TOTAL-10a: matched observed-only native ring and aperture sums.
FLEXIBLE09_SHA="ff39e060de65ba7eefb1df93855d489757d9627065eeec83a8d5876b9c45f15e"
TOTAL_EDGES=np.array([0.,5.,10.,20.,30.,40.,50.,60.,75.])


def observed_aperture_sums(rad,keep,images,ivars,area):
    """Signed native pixel-center apertures; no area restoration.

    Covariance is ONLY independent-pixel formal IVAR, conditional on the
    mask and geometry. No sky-fit or compact-fit error is included.
    """
    rad=np.asarray(rad,float);keep=np.asarray(keep,bool)
    if rad.shape!=keep.shape or not np.isfinite(rad).all() or np.any(rad<0) or not np.isfinite(area) or area<=0:
        raise ValueError("Invalid observed aperture geometry")
    if np.any(keep&(rad>=TOTAL_EDGES[-1])):
        raise ValueError("Observed aperture support extends past reference")
    geom=rad<TOTAL_EDGES[-1]
    if np.any(geom[0]) or np.any(geom[-1]) or np.any(geom[:,0]) or np.any(geom[:,-1]):
        raise ValueError("Geometric aperture touches crop boundary")
    ring=np.searchsorted(TOTAL_EDGES,rad,side="right")-1
    k=len(TOTAL_EDGES)-1
    n=np.bincount(ring[keep],minlength=k)
    ng=np.bincount(ring[geom],minlength=k)
    if np.any(ng<=0) or len(n)!=k or np.any(n>ng):
        raise ValueError("Invalid aperture ring census")
    sums=[];var=[]
    for b in FIT_BANDS:
        v=np.asarray(images[b]);iv=np.asarray(ivars[b])
        if v.shape!=rad.shape or iv.shape!=rad.shape or not np.isfinite(v[keep]).all() or not np.isfinite(iv[keep]).all() or np.any(iv[keep]<=0):
            raise ValueError("Invalid retained aperture pixels")
        sums.append(np.bincount(ring[keep],weights=v[keep],minlength=k))
        var.append(np.bincount(ring[keep],weights=1./iv[keep],minlength=k))
    flux=np.array(sums).T;variance=np.array(var).T
    cv=np.cumsum(variance,axis=0)
    return dict(ring_counts=n,geometric_ring_counts=ng,ring_observed_area_arcsec2=n*area,
                ring_coverage=n/ng,cumulative_counts=np.cumsum(n),
                cumulative_coverage=np.cumsum(n)/np.cumsum(ng),
                raw_ring_flux_nMgy=flux,raw_cumulative_flux_nMgy=np.cumsum(flux,axis=0),
                formal_ring_variance_nMgy2=variance,formal_cumulative_variance_nMgy2=cv,
                formal_cumulative_covariance_nMgy2={b:np.minimum.outer(cv[:,j],cv[:,j]) for j,b in enumerate(FIT_BANDS)})


def aperture_model_sums(rad,keep,measurement,galaxy,compact,sky,area):
    """Compare model predictions and measurements on identical pixels.

    No positive nuisance component distributed inside a group; residual
    therefore retains unmodeled source contamination and signed noise.
    """
    ring=np.searchsorted(TOTAL_EDGES,rad,side="right")-1
    k=len(TOTAL_EDGES)-1
    def sums(arr):
        return np.column_stack([np.bincount(ring[keep],weights=v[keep],minlength=k) for v in arr])
    n=measurement["ring_counts"]
    g=sums(galaxy);p=sums(compact);bg=n[:,None]*sky
    corrected=measurement["raw_ring_flux_nMgy"]-bg-p
    residual=corrected-g
    cum=np.cumsum(corrected,axis=0)
    variance=measurement["formal_cumulative_variance_nMgy2"]
    mean=np.divide(corrected,n[:,None],out=np.zeros_like(corrected),where=n[:,None]>0)
    # Flux signs always retained; formal S/N is conditional white-only.
    # No significance claims or surface-brightness extrapolation.
    sn=np.divide(cum,np.sqrt(variance),out=np.zeros_like(cum),where=variance>0)
    mag=[[float(22.5-2.5*np.log10(v)) if v>0 else None for v in row] for row in cum]
    color=[float(-2.5*np.log10(v[0]/v[1])) if np.all(v>0) else None for v in cum]
    mu=[[float(22.5-2.5*np.log10(v/area)) if n[i]>0 and v>0 else None for v in row]
        for i,row in enumerate(mean)]
    np.testing.assert_allclose(measurement["raw_ring_flux_nMgy"],corrected+bg+p,rtol=1e-10,atol=1e-9)
    np.testing.assert_allclose(corrected,g+residual,rtol=1e-10,atol=1e-9)
    return dict(sky_ring_flux_nMgy=bg,compact_ring_flux_nMgy=p,model_diffuse_ring_flux_nMgy=g,
                corrected_ring_flux_nMgy=corrected,corrected_cumulative_flux_nMgy=cum,
                model_diffuse_cumulative_flux_nMgy=np.cumsum(g,axis=0),
                signed_residual_ring_flux_nMgy=residual,signed_residual_cumulative_flux_nMgy=np.cumsum(residual,axis=0),
                conditional_corrected_aperture_AB=mag,conditional_corrected_aperture_color_gr=color,
                conditional_observed_mean_surface_brightness_AB_mag_arcsec2=mu,
                formal_white_only_cumulative_sn=sn)


def total10a_self_test():
    yy,xx=np.indices((181,181),dtype=float)
    rad=np.hypot(xx-90.,yy-90.)
    keep=(rad<75.)&((xx+yy)%5!=0)
    galaxy=[.002*np.exp(-rad/22.),.004*np.exp(-rad/22.)]
    compact=[.005*np.exp(-rad**2/4.),.01*np.exp(-rad**2/4.)]
    sky=np.array([.0001,-.0002])
    images={b:galaxy[j]+compact[j]+sky[j] for j,b in enumerate(FIT_BANDS)}
    ivars={b:np.full(rad.shape,1e8*(j+1)) for j,b in enumerate(FIT_BANDS)}
    m=observed_aperture_sums(rad,keep,images,ivars,1.)
    r=aperture_model_sums(rad,keep,m,galaxy,compact,sky,1.)
    np.testing.assert_allclose(r["signed_residual_ring_flux_nMgy"],0.,atol=1e-10)
    np.testing.assert_allclose(r["corrected_cumulative_flux_nMgy"][-1],[v[keep].sum() for v in galaxy],atol=1e-10)
    for j,b in enumerate(FIT_BANDS):
        C=m["formal_cumulative_covariance_nMgy2"][b]
        L=np.tril(np.ones(C.shape))
        np.testing.assert_allclose(C,(L*m["formal_ring_variance_nMgy2"][:,j])@L.T,atol=1e-12)
        np.testing.assert_allclose(C[-1,-1],np.sum(1/ivars[b][keep]),atol=1e-12)
    return True


def run_total10a(out,prior,isophotes,scene,groups,counts,core,node,area,east,north,rad,use,union,fine,
                 images,ivars,kernels,source,xy,jac,*,restore=False):
    for old in (prior,isophotes,scene):
        for key in ("support_sha256","candidate_source","group_keys","counts"):
            np.testing.assert_equal(out[key],old[key])
        for key in ("raw_mean_nMgy_pix","formal_mean_variance"):
            np.testing.assert_allclose(out[key],old[key],rtol=1e-10,atol=1e-12)
    out["total10a_self_test_pass"]=total10a_self_test()
    profile=(~core)&(out["group_keys"][:,3]==1)
    np.testing.assert_array_equal(np.flatnonzero(profile),scene["profile_group_indices"])
    supports={"all":use,"outer_complement":use&~(union&~fine),"catalogue_complement":use&~union}
    np.testing.assert_equal(supports["outer_complement"][use],~profile[groups[use]])
    measurements={k:observed_aperture_sums(rad,v,images,ivars,area) for k,v in supports.items()}
    m=measurements["all"]
    np.testing.assert_allclose(m["raw_cumulative_flux_nMgy"][-1],counts@np.asarray(out["raw_mean_nMgy_pix"]),rtol=1e-10,atol=1e-9)
    np.testing.assert_allclose(m["formal_cumulative_variance_nMgy2"][-1],(counts**2)@np.asarray(out["formal_mean_variance"]),rtol=1e-10,atol=1e-9)
    np.testing.assert_equal(m["cumulative_counts"][-1],out["observed_pixels"])
    results={}
    restoration={}
    if restore:
        out["total10c_self_test_pass"]=total10c_self_test()
    for name,n in (("elliptical_exp",1.),("elliptical_dev",4.)):
        key=name+":outer_profile:constant"
        archived=prior["flexible09_fits"][key]
        g=np.asarray(archived["geometry_node"])
        old=isophotes["isophote09_fits"][key]["constant"]
        np.testing.assert_array_equal(g,old["inner_node"])
        qa,templates=finite_elliptical_template(use.shape,*xy,jac,source,n,kernels)
        if templates is None:
            raise ValueError("Frozen compact template blocked")
        block_template=np.column_stack([group_mean(v,groups,counts) for v in templates])
        np.testing.assert_allclose(block_template,prior["compact_response"][name],rtol=1e-10,atol=1e-12)
        np.testing.assert_allclose(block_template,scene["compact_response"][name],rtol=1e-10,atol=1e-12)
        out["compact_response"][name]=block_template
        rr,_=ellipse(east,north,g)
        nodes=np.arange(0,np.ceil(rr.max()*4)/4+.251,.25)
        models={"sersic":old["fits"]["full"]}
        models.update({k:v["full"] for k,v in archived["recipes"].items()})
        rows={}
        restoration[key]={}
        if restore:
            donor_geometry=restoration_geometry(rad,east,north,g,area)
        for label,fit in models.items():
            if fit["status"]!="DIAGNOSTIC_NOT_ADOPTED":
                rows[label]=dict(status="BLOCKED_PARENT_FIT")
                if restore:
                    restoration[key][label]=dict(status="BLOCKED_PARENT_FIT")
                continue
            if label=="sersic":
                profiles=[sersic_intensity(nodes,*p) for p in fit["parameters"]]
                expected=fit["inner_mean_nMgy_pix"]
                intrinsic=np.vstack((np.zeros((1,2)),np.asarray(fit["intrinsic_profile"]["enclosed_flux_nMgy"])[:8]))
            else:
                intensity=np.asarray(fit["intensity_nMgy_pix"])
                profiles=(flexible_radial_basis(nodes,fit["taper_radius_arcsec"])@intensity).T
                expected=fit["galaxy_mean_nMgy_pix"]
                intrinsic=fit["model_enclosed_flux_nMgy"]
            galaxy=[fftconvolve(np.interp(rr,nodes,profiles[j]),kernels[b],mode="same") for j,b in enumerate(FIT_BANDS)]
            compact=[templates[j]*fit["compact_flux_nMgy"][j] for j in range(2)]
            np.testing.assert_allclose(np.column_stack([group_mean(v,groups,counts) for v in galaxy]),expected,rtol=1e-10,atol=1e-12)
            np.testing.assert_allclose(np.column_stack([group_mean(v,groups,counts) for v in compact]),fit["compact_mean_nMgy_pix"],rtol=1e-10,atol=1e-12)
            sky=np.asarray(fit["sky_coefficients_nMgy_pix"]).ravel()
            values={k:aperture_model_sums(rad,v,measurements[k],galaxy,compact,sky,area) for k,v in supports.items()}
            a=values["all"]
            np.testing.assert_allclose(a["model_diffuse_cumulative_flux_nMgy"][-1],counts@np.asarray(expected),rtol=1e-10,atol=1e-9)
            # Residual here includes archived nuisance, which is not a
            # measured pixel-resolved contamination template.
            np.testing.assert_allclose(a["signed_residual_cumulative_flux_nMgy"][-1],
                                       np.asarray(fit["residual_signed_nMgy"])+fit["nuisance_support_nMgy"],rtol=1e-10,atol=1e-9)
            rows[label]=dict(status="DIAGNOSTIC_NOT_ADOPTED",model_geometry_node=g,
                             fixed_sky_nMgy_pix=sky,compact_flux_nMgy=fit["compact_flux_nMgy"],
                             intrinsic_model_enclosed_flux_at_own_geometry_nMgy=intrinsic,
                             supports=values)
            if restore:
                corrected=np.stack([images[b]-sky[j]-compact[j] for j,b in enumerate(FIT_BANDS)],axis=-1)
                model=np.stack(galaxy,axis=-1)
                restoration[key][label]=dict(status="DIAGNOSTIC_NOT_ADOPTED",geometry_node=g,
                    supports={k:restore_aperture(donor_geometry,v,use,corrected,model,values[k])
                              for k,v in supports.items()})
        results[key]=rows
    if sum(map(len,results.values()))!=14:
        raise ValueError("Unexpected aperture model census")
    out.update(total10a_status="DIAGNOSTIC_NOT_ADOPTED",total10a_reference_node=node,
               total10a_pixel_area_arcsec2=area,total10a_edges_arcsec=TOTAL_EDGES,
               total10a_measurements=measurements,total10a_model_comparisons=results,n_total10a_models=14,
               total10a_policy="Frozen P4 a<75 native pixel-center apertures in common original reference geometry, identical gr pixels. All, outer-catalogue complement (retain fine core), and full catalogue complement; no missing flux restored. Direct signed ring/cumulative flux and independent-pixel formal IVAR covariance only. Compare two central morphologies, each prior single Sersic and six flexible full profiles with fixed fitted constant sky and compact flux; replay pixel models into native group means. No pixel allocation/subtraction of profiled nuisance; corrected measurement remains contaminated. Compare convolved model on identical support; intrinsic curves in each model's own geometry stored separately, not direct aperture flux. No asymptotic estimate, calibrated S/N, covariance or science adoption.",
               independent_validation=False)
    if restore:
        out.update(total10c_status="DIAGNOSTIC_NOT_ADOPTED",total10c_restoration=restoration,
            n_total10c_models=sum(map(len,restoration.values())),
            total10c_policy="Full geometric P4 pixel-center a<75 aperture. Distinguish invalid/Gaia-masked support from deliberately excluded catalogue strata. Keep signed sky/compact-corrected donor pixels unchanged; no group nuisance allocated. Fill by finite PSF diffuse model, direct unweighted 2.5 arcsec isophotal-bin donor mean (>=32 donors, >=30% bin coverage, >=4 occupied octants), or nearest native 180-degree reflection about fitted galaxy center (distance <=0.8 native pixel scale, donor must be retained). For the latter two, unresolved pixels explicitly fall back to the same diffuse model, with distinct flux/count accounting and pure-method completeness. Donor geometry is fitted model geometry, aperture geometry frozen P4. Compare all 14 archived models and three supports, no refitting, no input mutation, no new IVAR for filled pixels, no independent validation, calibrated covariance, membership or asymptotic total. Restoration is a conditional diagnostic, not adopted.")


# TOTAL-10b: conditional influence and exact aperture/fit-data overlap.
TOTAL10A_SHA="ae4fd75175b724b4b8a6daa460fa3f34418102be19646f81f54d9d50c23784b7"


def total_score_response(data,sigma,target,template,profile,external,noise,start):
    """Fixed geometry, active-stratum local score derivative for single Sersic.

    Data order: target rows interleaved gr, then external g, external r.
    Parameter order: six log Sersic parameters, two compact fluxes,
    two sky coefficients scaled by noise. No likelihood interpretation.
    """
    units=np.maximum(np.asarray(noise),1e-8)
    nt=len(data);sizes=[len(t["data"]) for t in external]
    offsets=[2*nt,2*nt+sizes[0]]
    y=np.concatenate([data.ravel()]+[t["data"] for t in external])
    sig=np.concatenate([sigma.ravel()]+[np.sqrt(t["variance"]+noise[j]**2) for j,t in enumerate(external)])
    z0=np.r_[np.log(np.asarray(start["parameters"])).ravel(),start["compact_flux_nMgy"],
             np.asarray(start["sky_coefficients_nMgy_pix"]).ravel()/units]
    if np.any(z0[6:8]<=1e-5) or np.any(z0[6:8]>=100.-1e-5):
        return dict(status="BLOCKED_COMPACT_BOUNDARY")
    def pred(z):
        mu=np.zeros(len(y));J=np.zeros((len(y),10))
        for j in range(2):
            sl=slice(3*j,3*j+3);p=z[sl]
            it=np.arange(j,2*nt,2);ie=np.arange(offsets[j],offsets[j]+sizes[j])
            def evaluate(a):
                pp=np.exp(a)
                nodes,R=target[j]
                g=R@sersic_intensity(nodes,*pp)
                e=np.concatenate([R@sersic_intensity(nodes,*pp) for nodes,R in external[j]["radial"]])
                return np.r_[g,e]
            ii=np.r_[it,ie];mu[ii]=evaluate(p)
            for k in range(3):
                delta=np.zeros(3);delta[k]=1e-5
                J[ii,3*j+k]=(evaluate(p+delta)-evaluate(p-delta))/(2e-5)
            mu[it]+=template[:,j]*z[6+j];J[it,6+j]=template[:,j]
            mu[ii]+=units[j]*z[8+j];J[ii,8+j]=units[j]
        return mu,J
    def score(z,details=False):
        mu,J=pred(z)
        r=(mu-y)/sig
        active=np.ones(len(y),bool)
        active[:2*nt]=(~profile[:,None]|(r[:2*nt].reshape(nt,2)>0)).ravel()
        r=np.where(active,r,0.)
        J=J/sig[:,None]*active[:,None]
        rt=r[:2*nt].reshape(nt,2);h=np.sqrt(1.+np.sum(rt**2,axis=1)/4.)
        w=r.copy();w[:2*nt]=(rt/h[:,None]).ravel()
        w[2*nt:]/=np.sqrt(1.+r[2*nt:]**2/4.)
        sc=J.T@w
        if not details:
            return sc,active
        # J^T D, including the off-diagonal derivative of joint soft-L1.
        D=np.eye(2)[None,:,:]/h[:,None,None]-rt[:,:,None]*rt[:,None,:]/(4*h[:,None,None]**3)
        JT_D=np.empty((10,len(y)))
        JT_D[:,:2*nt]=np.einsum("nik,nij->nkj",J[:2*nt].reshape(nt,2,10),D).transpose(1,0,2).reshape(10,2*nt)
        JT_D[:,2*nt:]=J[2*nt:].T/(1+r[2*nt:]**2/4.)**1.5
        return sc,active,JT_D*active[None,:]/sig[None,:],mu,r
    sc,active,Q,mu,r=score(z0,True)
    hess=[];switches=0
    for step in (1e-4,5e-5):
        H=np.empty((10,10))
        for k in range(10):
            delta=np.zeros(10);delta[k]=step
            a,ma=score(z0+delta);b,mb=score(z0-delta)
            H[:,k]=(a-b)/(2*step)
            switches+=int(np.sum(ma!=active)+np.sum(mb!=active))
        hess.append(H)
    H=hess[-1];scale=np.sqrt(np.maximum(np.abs(np.diag(H)),1e-30))
    normal=H/scale[:,None]/scale[None,:]
    sym=(normal+normal.T)/2
    eigen=np.linalg.eigvalsh(sym)
    asym=float(np.linalg.norm(normal-normal.T)/max(np.linalg.norm(sym),1e-30))
    rel=float(np.linalg.norm((hess[0]-H)/scale[:,None]/scale[None,:])/max(np.linalg.norm(sym),1e-30))
    info=dict(hessian_scaled_eigenvalues=eigen,relative_hessian_asymmetry=asym,
              relative_hessian_step_change=rel,active_switch_count=switches,
              active_target_rows=active[:2*nt].reshape(nt,2).sum(axis=0))
    if eigen[0]<=0 or eigen[-1]/eigen[0]>1e10 or asym>1e-3 or rel>1e-3 or switches:
        return dict(status="BLOCKED_SCORE_HESSIAN",**info)
    H=(H+H.T)/2
    stationarity=float(np.max(abs(np.linalg.solve(H,sc))))
    info["max_abs_newton_step"]=stationarity
    if stationarity>1e-3:
        return dict(status="BLOCKED_SCORE_STATIONARITY",**info)
    A=np.linalg.solve(H,Q)
    # Check archived forward model before any covariance propagation.
    expected=np.asarray(start["inner_mean_nMgy_pix"])+start["compact_mean_nMgy_pix"]+np.asarray(start["sky_coefficients_nMgy_pix"]).ravel()
    np.testing.assert_allclose(mu[:2*nt].reshape(nt,2),expected,rtol=1e-10,atol=1e-12)
    return dict(status="CONDITIONAL_SCORE_RESPONSE",influence=A,parameters_scaled=z0,
                sky_units_nMgy_pix=units,**info)


def aperture_covariance_propagation(V,W,v,A,B,M,coherent):
    """Exact linearized white overlap plus optional group-coherent stresses."""
    P=B@A
    correction=(P*v[None,:])@P.T
    cross=W@P.T
    white=V+correction-cross-cross.T
    result=dict(raw_white=V,fitted_correction_white=correction,raw_correction_cross_white=cross,
                corrected_white=(white+white.T)/2)
    for name,K in coherent.items():
        C=(M-P)@K@(M-P).T
        result[name]=result["corrected_white"]+(C+C.T)/2
    for name,C in result.items():
        if name=="raw_correction_cross_white":
            continue
        if not np.isfinite(C).all() or np.linalg.eigvalsh((C+C.T)/2)[0]<-1e-8*max(1.,np.max(abs(C))):
            raise ValueError("Non-PSD covariance: "+name)
    return result


def total10b_self_test():
    # Pixel-space oracle with overlapping ring sums and fitted corrections.
    # Three independent pixels, two fitted means, one external datum.
    L=np.array([[1.,0.,0.,0.],[1.,1.,1.,0.]])
    D=np.array([[.5,.5,0.,0.],[0.,0.,1.,0.],[0.,0.,0.,1.]])
    var=np.array([.5,.8,1.2,.3]);V=(L*var)@L.T;W=(L*var)@D.T
    v=np.diag((D*var)@D.T)
    A=np.array([[.4,.1,.5]]);B=np.array([[1.],[3.]])
    M=np.array([[1.,0.,0.],[2.,1.,0.]])
    K=np.array([[1.,.2,.1],[.2,1.,.3],[.1,.3,1.]])
    got=aperture_covariance_propagation(V,W,v,A,B,M,{"stress":K})
    exact=L-B@A@D
    np.testing.assert_allclose(got["corrected_white"],(exact*var)@exact.T,atol=1e-12)
    np.testing.assert_allclose(got["stress"],got["corrected_white"]+(M-B@A)@K@(M-B@A).T,atol=1e-12)
    return True


def run_total10b(out,receipt,isophotes,scene,root,sc,entries,groups,counts,core,node,area,east,north,rad,
                 use,union,fine,images,ivars,kernels,source,xy,jac,data,formal,scales,noise):
    from scipy.spatial.distance import cdist
    for old in (receipt,isophotes,scene):
        for key in ("support_sha256","candidate_source","group_keys","counts"):
            np.testing.assert_equal(out[key],old[key])
        for key,value in (("raw_mean_nMgy_pix",data),("formal_mean_variance",formal)):
            np.testing.assert_allclose(value,old[key],rtol=1e-10,atol=1e-12)
    out["total10b_self_test_pass"]=total10b_self_test()
    profile=(~core)&(out["group_keys"][:,3]==1)
    np.testing.assert_array_equal(np.flatnonzero(profile),scene["profile_group_indices"])
    supports={"all":use,"outer_complement":use&~(union&~fine),"catalogue_complement":use&~union}
    measurements={k:observed_aperture_sums(rad,m,images,ivars,area) for k,m in supports.items()}
    for key,m in measurements.items():
        np.testing.assert_equal(clean(m),receipt["total10a_measurements"][key])
    ops=[native_geometry_adjoint(groups,counts,kernels[b],east,north) for b in FIT_BANDS]
    external=sky_native_blocks(root,sc,kernels,node,entries,geometry_operators=True)
    for b in FIT_BANDS:
        for key in ("records","data","design","variance","quadrant","full_target_hull"):
            np.testing.assert_equal(clean(external[b][key]),isophotes["sky07_external"][b][key])
    nt=len(counts)
    v=np.concatenate([formal.ravel()]+[external[b]["variance"] for b in FIT_BANDS])
    gx=group_mean(east,groups,counts);gy=group_mean(north,groups,counts)
    pos=np.vstack((np.repeat(np.column_stack((gx,gy)),2,axis=0),
                   *[external[b]["design"][:,1:]*100. for b in FIT_BANDS]))
    band=np.r_[np.tile([0,1],nt),np.zeros(len(external["g"]["data"]),int),np.ones(len(external["r"]["data"]),int)]
    same=band[:,None]==band[None,:]
    amplitude=noise[band,None]*noise[band][None,:]
    spatial=np.exp(-cdist(pos,pos)/33.536)
    # Explicit uncalibrated group-level stress; common offset within each
    # native group, shared across target and external positions via kernel.
    coherent={"white_plus_group_independent":np.diag(noise[band]**2),
              "white_plus_exp33p5_rho0":amplitude*spatial*same,
              "white_plus_exp33p5_rho0p7":amplitude*spatial*np.where(same,1.,.7)}
    result={}
    for name,n in (("elliptical_exp",1.),("elliptical_dev",4.)):
        key=name+":outer_profile:constant"
        archived=isophotes["isophote09_fits"][key]["constant"]
        g=np.asarray(archived["inner_node"]);fit=archived["fits"]["full"]
        qa,templates=finite_elliptical_template(use.shape,*xy,jac,source,n,kernels)
        if templates is None:
            raise ValueError("Frozen compact template blocked")
        template=np.column_stack([group_mean(im,groups,counts) for im in templates])
        np.testing.assert_allclose(template,receipt["compact_response"][name],rtol=1e-10,atol=1e-12)
        out["compact_response"][name]=template
        target=[radialize_adjoint(op,g) for op in ops]
        ext=[]
        for b in FIT_BANDS:
            t=dict(external[b]);t["radial"]=[radialize_adjoint(op,g) for op in t["geometry_operators"]];ext.append(t)
        info=total_score_response(data,scales["coherent_floor"],target,template,profile,ext,noise,fit)
        rows={}
        result[key]=dict(score_response=info,supports=rows)
        if info["status"]!="CONDITIONAL_SCORE_RESPONSE":
            continue
        A=info["influence"];units=info["sky_units_nMgy_pix"]
        for support,keep in supports.items():
            m=measurements[support]
            radii=TOTAL_EDGES[1:]
            V=np.zeros((16,16));W=np.zeros((16,len(v)));M=np.zeros_like(W);B=np.zeros((16,10))
            for j,b in enumerate(FIT_BANDS):
                V[j::2,j::2]=m["formal_cumulative_covariance_nMgy2"][b]
                iv=ivars[b]
                for i,r in enumerate(radii):
                    mask=keep&(rad<r);ids=groups[mask]
                    k=2*i+j
                    W[k,j:2*nt:2]=np.bincount(ids,weights=1./iv[mask],minlength=nt)/counts
                    M[k,j:2*nt:2]=np.bincount(ids,minlength=nt)
                    B[k,6+j]=templates[j][mask].sum()
                    B[k,8+j]=mask.sum()*units[j]
            old=receipt["total10a_model_comparisons"][key]["sersic"]["supports"][support]
            np.testing.assert_allclose(B[0::2,6]*fit["compact_flux_nMgy"][0],np.cumsum(np.asarray(old["compact_ring_flux_nMgy"])[:,0]),atol=1e-9)
            np.testing.assert_allclose(B[1::2,7]*fit["compact_flux_nMgy"][1],np.cumsum(np.asarray(old["compact_ring_flux_nMgy"])[:,1]),atol=1e-9)
            if support=="all":
                np.testing.assert_allclose(W[-2,0:2*nt:2],counts*formal[:,0],rtol=1e-10,atol=1e-12)
                np.testing.assert_allclose(W[-1,1:2*nt:2],counts*formal[:,1],rtol=1e-10,atol=1e-12)
            cov=aperture_covariance_propagation(V,W,v,A,B,M,coherent)
            flux=np.asarray(old["corrected_cumulative_flux_nMgy"])
            summaries={}
            for label,C in cov.items():
                if label in ("raw_correction_cross_white","fitted_correction_white"):
                    continue
                sd=np.sqrt(np.maximum(np.diag(C),0.)).reshape(8,2)
                color=[]
                for i in range(8):
                    if np.all(flux[i]>0):
                        grad=2.5/np.log(10)*np.array([-1/flux[i,0],1/flux[i,1]])
                        color.append(float(np.sqrt(max(0.,grad@C[2*i:2*i+2,2*i:2*i+2]@grad))))
                    else:
                        color.append(None)
                summaries[label]=dict(flux_sd_nMgy=sd,linearized_color_sd_mag=color)
            rows[support]=dict(status="CONDITIONAL_NOT_CALIBRATED",raw_fitdata_cross_white=W,
                               aperture_group_counts=M,correction_parameter_jacobian=B,
                               covariance_nMgy2=cov,summary=summaries)
    out.update(total10b_status="DIAGNOSTIC_NOT_ADOPTED",total10b_fits=result,total10b_data_variance_white=v,
               total10b_policy="Two frozen constant-geometry single Sersic outer-profile fits, EXP/DEV. Exact native aperture/group overlap and external formal IVAR; full local score Hessian by finite differences with stationarity/active-set/PSD gates, conditional first-order sky and compact subtraction influence (including diffuse parameter coupling). No covariance of geometry, PSF, model choice, membership, nonlocal source residual or calibration. White formal propagation plus explicit group-level coherent stresses independent or exp33.536 arcsec with rho=0 or .7, same fixed conditional scales; not estimated/calibrated noise. Interleaved gr covariance at eight aperture radii. No missing flux or asymptotic estimate.",
               independent_validation=False)


# TOTAL-10c: explicit conditional missing-light restoration, no data imputation.
TOTAL10B_SHA="80b511b4fcf0c5603402aa3edfeb76acd580cdd2015d0c67419c13d81aec0313"
RESTORATION_BIN_ARCSEC=2.5
RESTORATION_METHODS=("model","isophote_then_model","symmetry_then_model")


def restoration_geometry(rad,east,north,node,area):
    """Fixed aperture, model-specific radial donor bins and reflection map."""
    from scipy.spatial import cKDTree
    geom=rad<TOTAL_EDGES[-1]
    if not geom.any() or np.any(geom[0]) or np.any(geom[-1]) or np.any(geom[:,0]) or np.any(geom[:,-1]):
        raise ValueError("Restoration aperture touches crop boundary")
    r, _=ellipse(east,north,node)
    # Octants in tangent plane about the same fitted center. This is a
    # coverage check, not an assumption that isophotes are circular.
    phi=np.mod(np.arctan2(north-node[1],east-node[0]),2*np.pi)
    octant=np.minimum(7,np.floor(phi/(np.pi/4.)).astype(int))
    ix=np.flatnonzero(geom)
    xy=np.column_stack((east.ravel()[ix],north.ravel()[ix]))
    dist,nearest=cKDTree(xy).query(2*np.asarray(node[:2])-xy,k=1)
    reflection=np.full(rad.size,-1,int)
    ok=dist<=.8*np.sqrt(area)
    reflection[ix[ok]]=ix[nearest[ok]]
    bins=np.floor(r/RESTORATION_BIN_ARCSEC).astype(int)
    return dict(geom=geom,ring=np.searchsorted(TOTAL_EDGES,rad,side="right")-1,
                bins=bins,octant=octant,reflection=reflection.reshape(rad.shape))


def restore_aperture(geometry,keep,original_use,corrected,model,archived):
    """Integrate observed and reconstructed light separately.

    Do not overwrite any FITS pixel, assign IVAR, or use excluded pixel
    values as donors. A failed donor gate is explicit model fallback.
    """
    geom=geometry["geom"];ring=geometry["ring"];bins=geometry["bins"]
    keep=np.asarray(keep,bool);original_use=np.asarray(original_use,bool)
    if (keep.shape!=geom.shape or corrected.shape!=geom.shape+(2,) or model.shape!=corrected.shape
            or np.any(keep&~original_use) or np.any(original_use&~geom)
            or not np.isfinite(corrected[keep]).all() or not np.isfinite(model[geom]).all()):
        raise ValueError("Invalid restoration inputs")
    k=len(TOTAL_EDGES)-1
    def sums(values,mask):
        return np.column_stack([np.bincount(ring[mask],weights=values[...,j][mask],minlength=k)
                                for j in range(2)])
    def census(mask):
        return np.bincount(ring[mask],minlength=k)
    missing=geom&~keep
    invalid=geom&~original_use
    catalogue=original_use&~keep
    observed=sums(corrected,keep)
    np.testing.assert_allclose(observed,archived["corrected_ring_flux_nMgy"],rtol=1e-10,atol=1e-9)
    np.testing.assert_allclose(sums(model,keep),archived["model_diffuse_ring_flux_nMgy"],rtol=1e-10,atol=1e-9)
    np.testing.assert_array_equal(census(keep)+census(invalid)+census(catalogue),census(geom))
    nb=int(bins[geom].max())+1
    n_geom=np.bincount(bins[geom],minlength=nb)
    n_donor=np.bincount(bins[keep],minlength=nb)
    oc=np.bincount(8*bins[keep]+geometry["octant"][keep],minlength=8*nb).reshape(nb,8)
    coverage=np.divide(n_donor,n_geom,out=np.zeros(nb),where=n_geom>0)
    good=(n_donor>=32)&(coverage>=.30)&((oc>0).sum(axis=1)>=4)
    means=np.column_stack([np.divide(np.bincount(bins[keep],weights=corrected[...,j][keep],minlength=nb),
                                    n_donor,out=np.zeros(nb),where=n_donor>0) for j in range(2)])
    # Outside geom bins may exceed nb; never index them.
    iso=np.zeros_like(keep)
    iso[missing]=good[bins[missing]]
    ip=np.zeros_like(corrected)
    ip[iso]=means[bins[iso]]
    ref=geometry["reflection"]
    sym=np.zeros_like(keep)
    eligible=missing&(ref>=0)
    sym[eligible]=keep.ravel()[ref[eligible]]
    sp=np.zeros_like(corrected)
    sp[sym]=corrected.reshape(-1,2)[ref[sym]]
    result={}
    for name,donor,values in (("model",np.zeros_like(keep),np.zeros_like(corrected)),
                              ("isophote_then_model",iso,ip),("symmetry_then_model",sym,sp)):
        fallback=missing&~donor
        nf=census(fallback);nd=census(donor)
        np.testing.assert_array_equal(nf+nd,census(missing))
        filled_data=sums(values,donor)
        filled_model=sums(model,fallback)
        filled=filled_data+filled_model
        restored=observed+filled
        cum=np.cumsum(restored,axis=0)
        frac=np.divide(np.cumsum(filled,axis=0),cum,out=np.zeros_like(cum),where=cum!=0)
        # Fraction is signed and undefined for zero total; no clipping.
        fractions=[[float(frac[i,j]) if cum[i,j]!=0 else None for j in range(2)] for i in range(k)]
        mags=[[float(22.5-2.5*np.log10(x)) if x>0 else None for x in v] for v in cum]
        colors=[float(-2.5*np.log10(v[0]/v[1])) if np.all(v>0) else None for v in cum]
        pure=np.cumsum(observed+filled_data,axis=0)
        pure_values=[[float(x) for x in pure[i]] if np.sum(nf[:i+1])==0 else None for i in range(k)]
        # Separately audit each physical category of missing support.
        categories={}
        for label,mask in (("original_excluded",invalid),("catalogue_excluded",catalogue)):
            categories[label]=dict(donor_ring_counts=census(mask&donor),
                model_ring_counts=census(mask&fallback),
                donor_ring_flux_nMgy=sums(values,mask&donor),
                model_ring_flux_nMgy=sums(model,mask&fallback))
        np.testing.assert_allclose(sum(np.asarray(v["donor_ring_flux_nMgy"])+v["model_ring_flux_nMgy"] for v in categories.values()),filled,atol=1e-9,rtol=1e-10)
        result[name]=dict(observed_ring_flux_nMgy=observed,donor_ring_counts=nd,model_ring_counts=nf,
            donor_ring_flux_nMgy=filled_data,model_ring_flux_nMgy=filled_model,
            restored_ring_flux_nMgy=restored,restored_cumulative_flux_nMgy=cum,
            restored_cumulative_AB=mags,restored_cumulative_color_gr=colors,
            signed_restored_light_fraction=fractions,pure_donor_cumulative_flux_nMgy=pure_values,
            pure_donor_complete=bool(not fallback.any()),missing_categories=categories)
    return dict(geometric_ring_counts=census(geom),observed_ring_counts=census(keep),
                original_excluded_ring_counts=census(invalid),catalogue_excluded_ring_counts=census(catalogue),
                model_full_ring_flux_nMgy=sums(model,geom),
                isophote_diagnostics=dict(bin_width_arcsec=RESTORATION_BIN_ARCSEC,
                    geometric_count=n_geom,donor_count=n_donor,donor_octant_count=(oc>0).sum(axis=1),
                    coverage=coverage,passed=good,donor_mean_nMgy_pix=means),
                methods=result)


def total10c_self_test():
    yy,xx=np.indices((181,181),dtype=float)
    e=xx-90.;n=yy-90.;rad=np.hypot(e,n)
    node=np.array([0.,0.,1.,0.])
    geom=rad<75.
    original=geom&~((e>20)&(e<24)&(n>0)&(n<10))
    keep=original&~((e>8)&(e<18)&(n>5)&(n<15))
    # Exactly constant light in each donor bin, including a signed band;
    # all reflected donors have the exact same radial intensity.
    model=np.stack((.01+np.floor(rad/2.5)*.0001,-.002+rad*0),axis=-1)
    corrected=model.copy()
    corrected[~keep]=np.nan
    geometry=restoration_geometry(rad,e,n,node,1.)
    def sums(values):
        return np.column_stack([np.bincount(geometry["ring"][keep],weights=values[...,j][keep],minlength=8) for j in range(2)])
    a=dict(corrected_ring_flux_nMgy=sums(corrected),model_diffuse_ring_flux_nMgy=sums(model))
    out=restore_aperture(geometry,keep,original,corrected,model,a)
    for name,v in out["methods"].items():
        np.testing.assert_allclose(v["restored_cumulative_flux_nMgy"][-1],model[geom].sum(axis=0),rtol=1e-10,atol=1e-9)
        assert v["restored_cumulative_color_gr"][-1] is None
        if name!="model":
            assert np.sum(v["donor_ring_counts"])>0
    # A fully covered symmetric mask pair deliberately removes donors;
    # fallback must remain explicit rather than using masked measurements.
    more=keep&~((e< -8)&(e> -18)&(n< -5)&(n> -15))
    corrected[~more]=np.nan
    keep=more
    a=dict(corrected_ring_flux_nMgy=sums(corrected),model_diffuse_ring_flux_nMgy=sums(model))
    out=restore_aperture(geometry,keep,original,corrected,model,a)
    assert np.sum(out["methods"]["symmetry_then_model"]["model_ring_counts"])>0
    return True


# TOTAL-10d: artificial masks, training-only diffuse fit, known-truth stress.
TOTAL10C_SHA="b53b23634a7beae7589f63ff1ef9d82f12dcab228ff5c81b2378d15efeefc55e"


def mask_recovery_fit(data,design,sigma):
    """Fit signed retained group means only, independently by band."""
    p=[];details=[]
    for j,(nodes,R) in enumerate(design):
        y=data[:,j];w=sigma[:,j]
        def fun(z):
            return (R@sersic_intensity(nodes,*np.exp(z))-y)/w
        lo=np.log([.0001,5.,.35]);hi=np.log([2.,120.,4.])
        trials=[least_squares(fun,np.log(start),bounds=(lo,hi),loss="soft_l1",
                             f_scale=2.,x_scale="jac",max_nfev=250,
                             ftol=1e-9,xtol=1e-9,gtol=1e-9)
                for start in ([.015,25.,.7],[.03,45.,1.2])]
        f=min(trials,key=lambda v:v.cost)
        J=f.jac/np.maximum(np.linalg.norm(f.jac,axis=0),1e-30)
        rank=int(np.linalg.matrix_rank(J))
        boundary=bool(np.any(f.active_mask) or np.any(np.minimum(f.x-lo,hi-f.x)<1e-5))
        good=bool(f.success and rank==3 and not boundary)
        p.append(np.exp(f.x))
        details.append(dict(success=bool(f.success),rank=rank,boundary=boundary,usable=good,
                            objective=float(2*f.cost),all_start_objectives=[float(2*v.cost) for v in trials]))
    return dict(status="DIAGNOSTIC_NOT_ADOPTED" if all(v["usable"] for v in details) else "BLOCKED_TRAINING_FIT",
                parameters=np.asarray(p),bands=details)


def mask_recovery_self_test():
    nodes=np.arange(0.,100.25,.25)
    R=np.eye(len(nodes))[::4]
    p=np.array([[.018,24.,.8],[.032,28.,.9]])
    y=np.column_stack([R@sersic_intensity(nodes,*v) for v in p])
    f=mask_recovery_fit(y,[(nodes,R)]*2,np.full_like(y,.0005))
    assert f["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(f["parameters"],p,rtol=1e-5,atol=1e-8)
    return True


def recovery_ring_sum(values,mask,geometry):
    return np.column_stack([np.bincount(geometry["ring"][mask],weights=values[...,j][mask],minlength=8)
                            for j in range(2)])


def recovery_truth_metrics(estimate,truth,reference):
    estimate=np.asarray(estimate);truth=np.asarray(truth);reference=np.asarray(reference)
    delta=estimate-truth
    # Error relative to positive reference aperture flux, not a division
    # by potentially zero or negative measured withheld flux.
    relative=delta.sum(axis=0)/reference
    return dict(signed_ring_error_nMgy=delta,signed_total_error_nMgy=delta.sum(axis=0),
                absolute_ring_error_sum_nMgy=np.abs(delta).sum(axis=0),
                relative_error_to_reference_aperture=relative)


def run_mask_recovery(out,prior,isophotes,scene,groups,counts,core,area,east,north,rad,use,union,fine,
                      images,ivars,kernels,source,xy,jac,noise):
    for old in (prior,isophotes,scene):
        for key in ("support_sha256","candidate_source","group_keys","counts"):
            np.testing.assert_equal(out[key],old[key])
        for key in ("raw_mean_nMgy_pix","formal_mean_variance"):
            np.testing.assert_allclose(out[key],old[key],rtol=1e-10,atol=1e-12)
    out["total10d_self_test_pass"]=mask_recovery_self_test()
    profile=(~core)&(out["group_keys"][:,3]==1)
    np.testing.assert_array_equal(np.flatnonzero(profile),scene["profile_group_indices"])
    supports={"outer_complement":use&~(union&~fine),"catalogue_complement":use&~union}
    results={}
    for name,n in (("elliptical_exp",1.),("elliptical_dev",4.)):
        key=name+":outer_profile:constant"
        ar=isophotes["isophote09_fits"][key]["constant"]
        g=np.asarray(ar["inner_node"]);old=ar["fits"]["full"]
        qa,templates=finite_elliptical_template(use.shape,*xy,jac,source,n,kernels)
        if templates is None:
            raise ValueError("Frozen compact template blocked")
        block_template=np.column_stack([group_mean(v,groups,counts) for v in templates])
        np.testing.assert_allclose(block_template,prior["compact_response"][name],rtol=1e-10,atol=1e-12)
        out["compact_response"][name]=block_template
        geometry=restoration_geometry(rad,east,north,g,area)
        geom=geometry["geom"]
        rr,_=ellipse(east,north,g);e=east-g[0];nn=north-g[1]
        nodes=np.arange(0,np.ceil(rr.max()*4)/4+.251,.25)
        old_model=np.stack([fftconvolve(np.interp(rr,nodes,sersic_intensity(nodes,*old["parameters"][j])),
                                       kernels[b],mode="same") for j,b in enumerate(FIT_BANDS)],axis=-1)
        np.testing.assert_allclose(np.column_stack([group_mean(old_model[...,j],groups,counts) for j in range(2)]),
                                   old["inner_mean_nMgy_pix"],rtol=1e-10,atol=1e-12)
        sky=np.asarray(old["sky_coefficients_nMgy_pix"]).ravel()
        real=np.stack([images[b]-sky[j]-templates[j]*old["compact_flux_nMgy"][j]
                       for j,b in enumerate(FIT_BANDS)],axis=-1)
        # Fixed pre-existing correction: real holdout is conditional on
        # full-data sky/compact/geometry, NOT independent validation.
        masks={"central":np.hypot(e,nn)<8.,
               "offset":np.hypot(e-20.,nn-15.)<12.,
               "opposite_pair":(np.hypot(e-20.,nn-15.)<12.)|(np.hypot(e+20.,nn+15.)<12.),
               "sector":(e>=0)&(nn>=0)&(rr>=10.)}
        scenes={"real_conditional":(real,None)}
        if name=="elliptical_dev":
            # Truth intentionally differs from archived target and fitting
            # start. Asymmetry is not represented in the fallback family.
            p=np.array([[.016,23.,.85],[.029,28.,.9]])
            base=[np.interp(rr,nodes,sersic_intensity(nodes,*v)) for v in p]
            theta=np.arctan2(nn,e)
            for label in ("smooth","asymmetric"):
                intrinsic=[]
                for j,v in enumerate(base):
                    if label=="asymmetric":
                        v=v*(1.+(.35 if j==0 else .20)*np.cos(theta-.6))
                        v=v+(.003 if j==0 else .002)*np.exp(-.5*((e-20.)**2+(nn-15.)**2)/4.**2)
                    intrinsic.append(v)
                truth=np.stack([fftconvolve(v,kernels[b],mode="same")
                                for v,b in zip(intrinsic,FIT_BANDS)],axis=-1)
                scenes[label+"_noiseless"]=(truth,truth)
                scenes[label+"_residual_stress"]=(truth+(real-old_model),truth)
        recipes={}
        for support,base_keep in supports.items():
            ref_real=recovery_ring_sum(real,base_keep,geometry)
            np.testing.assert_allclose(ref_real,
                prior["total10c_restoration"][key]["sersic"]["supports"][support]["methods"]["model"]["observed_ring_flux_nMgy"],
                rtol=1e-10,atol=1e-9)
            masks_out={}
            for mask_name,mask in masks.items():
                hidden=base_keep&mask;keep=base_keep&~mask
                if np.any(keep&hidden) or not np.array_equal(keep|hidden,base_keep):
                    raise ValueError("Artificial mask partition differs")
                # Reuse original group partition restricted to training,
                # reindex and recompute group means/IVAR. No hidden values.
                ids,inv=np.unique(groups[keep],return_inverse=True)
                gg=np.full(use.shape,-1,int);gg[keep]=inv
                cc=np.bincount(inv,minlength=len(ids))
                record=dict(n_train_pixels=int(keep.sum()),n_hidden_pixels=int(hidden.sum()),
                            n_originally_excluded_pixels=int((geom&~base_keep).sum()),
                            training_sha256=native_boolean_mask_sha256(keep),
                            hidden_sha256=native_boolean_mask_sha256(hidden),
                            n_train_groups=len(cc),scenes={})
                masks_out[mask_name]=record
                if hidden.sum()<32 or len(cc)<24:
                    for label in scenes:
                        record["scenes"][label]=dict(status="BLOCKED_MASK_SUPPORT")
                    continue
                ops=[native_geometry_adjoint(gg,cc,kernels[b],east,north) for b in FIT_BANDS]
                design=[radialize_adjoint(op,g) for op in ops]
                variance=np.column_stack([np.bincount(inv,weights=1./ivars[b][keep],minlength=len(cc))/cc**2
                                          for b in FIT_BANDS])
                sigma=np.sqrt(variance+np.asarray(noise)[None,:]**2)
                for label,(values,truth) in scenes.items():
                    retained=np.full(real.shape,np.nan);retained[keep]=values[keep]
                    means=np.column_stack([group_mean(retained[...,j],gg,cc) for j in range(2)])
                    f=mask_recovery_fit(means,design,sigma)
                    q=dict(status=f["status"],training_fit=f)
                    record["scenes"][label]=q
                    if f["status"]!="DIAGNOSTIC_NOT_ADOPTED":
                        continue
                    model=np.stack([fftconvolve(np.interp(rr,nodes,sersic_intensity(nodes,*f["parameters"][j])),
                                               kernels[b],mode="same") for j,b in enumerate(FIT_BANDS)],axis=-1)
                    np.testing.assert_allclose(np.column_stack([group_mean(model[...,j],gg,cc) for j in range(2)]),
                            np.column_stack([R@sersic_intensity(nd,*f["parameters"][j]) for j,(nd,R) in enumerate(design)]),
                            rtol=1e-10,atol=1e-12)
                    archive=dict(corrected_ring_flux_nMgy=recovery_ring_sum(retained,keep,geometry),
                                 model_diffuse_ring_flux_nMgy=recovery_ring_sum(model,keep,geometry))
                    restored=restore_aperture(geometry,keep,base_keep,retained,model,archive)
                    # Only now access hidden real pixels for scoring.
                    reference=values if truth is None else truth
                    hidden_flux=recovery_ring_sum(reference,hidden,geometry)
                    base_flux=recovery_ring_sum(reference,base_keep,geometry).sum(axis=0)
                    q.update(hidden_reference_ring_flux_nMgy=hidden_flux,reference_base_aperture_flux_nMgy=base_flux,
                             restoration=restored,metrics={})
                    if np.any(base_flux<=0):
                        q["status"]="BLOCKED_NONPOSITIVE_REFERENCE"
                        continue
                    for method,v in restored["methods"].items():
                        cat=v["missing_categories"]["catalogue_excluded"]
                        estimate=np.asarray(cat["donor_ring_flux_nMgy"])+cat["model_ring_flux_nMgy"]
                        metrics=recovery_truth_metrics(estimate,hidden_flux,base_flux)
                        if truth is not None:
                            truth_full=recovery_ring_sum(truth,geom,geometry)
                            true_missing=recovery_ring_sum(truth,geom&~keep,geometry)
                            filled=np.asarray(v["donor_ring_flux_nMgy"])+v["model_ring_flux_nMgy"]
                            metrics["all_missing"]=recovery_truth_metrics(filled,true_missing,truth_full.sum(axis=0))
                            metrics["full_aperture"]=recovery_truth_metrics(v["restored_ring_flux_nMgy"],truth_full,truth_full.sum(axis=0))
                            rec=np.asarray(v["restored_cumulative_flux_nMgy"])[-1]
                            metrics["full_aperture_delta_mag"]=-2.5*np.log10(rec/truth_full.sum(axis=0)) if np.all(rec>0) else None
                        q["metrics"][method]=metrics
                    print("TOTAL-10d",name,support,mask_name,label,q["status"],flush=True)
            recipes[support]=masks_out
        results[key]=dict(geometry_node=g,supports=recipes)
    attempts=[v for q in results.values() for sup in q["supports"].values() for mask in sup.values() for v in mask["scenes"].values()]
    if len(attempts)!=48:
        raise ValueError("Unexpected artificial mask census")
    out.update(total10d_status="DIAGNOSTIC_NOT_ADOPTED",total10d_recovery=results,n_total10d_attempts=len(attempts),
               total10d_status_counts={k:sum(v["status"]==k for v in attempts) for k in sorted({v["status"] for v in attempts})},
               total10d_policy="Four fixed artificial masks (central 8 arcsec, offset circle 12 arcsec at east20 north15, opposite pair, positive east/north sector outside elliptical10). Both original clean supports; real conditional EXP/DEV, DEV-only smooth/asymmetric synthetic truth with noiseless and target-residual stress. Refit single Sersic using only retained native group means with recomputed formal IVAR and fixed coherent floor, signed separable soft-L1; two generic starts, retain blocked fits. Hidden pixels are NaN for restoration; reference used only for scoring. Real holdout conditional on full-data geometry/sky/compact correction and includes noise/contamination; not independent truth. Synthetic truth convolved with same finite PSF; residual stress is not independent blank background. Compare all 10c methods with same gates, separate artificial hidden vs all missing and full aperture errors. No method adoption, independent field calibration, restored covariance or asymptotic inference.",
               independent_validation=False)


# TOTAL-10e: conditional restored aperture covariance, fixed donor assignment.
TOTAL10D_SHA="6c2f43b4e7bc7872a55eeeb13cd2c44417d59303c45a22ee301466503bf16552"


def restoration_weights(geometry,keep,method):
    """Cumulative linear weights on retained pixels and fallback masks.

    Donors may lie outside the aperture being integrated, but never
    outside the full frozen donor support. Same gates as restore_aperture.
    """
    geom=geometry["geom"];bins=geometry["bins"];ring=geometry["ring"]
    if method not in RESTORATION_METHODS or np.any(keep&~geom):
        raise ValueError("Invalid restoration weights")
    missing=geom&~keep
    nb=int(bins[geom].max())+1
    ng=np.bincount(bins[geom],minlength=nb)
    nd=np.bincount(bins[keep],minlength=nb)
    oc=np.bincount(8*bins[keep]+geometry["octant"][keep],minlength=8*nb).reshape(nb,8)
    coverage=np.divide(nd,ng,out=np.zeros(nb),where=ng>0)
    good=(nd>=32)&(coverage>=.30)&((oc>0).sum(axis=1)>=4)
    donor=np.zeros_like(keep)
    ref=geometry["reflection"]
    if method=="isophote_then_model":
        donor[missing]=good[bins[missing]]
    elif method=="symmetry_then_model":
        eligible=missing&(ref>=0)
        donor[eligible]=keep.ravel()[ref[eligible]]
    fallback=missing&~donor
    ids=np.flatnonzero(keep)
    lookup=np.full(keep.size,-1,int);lookup[ids]=np.arange(len(ids))
    L=[];F=[]
    for i in range(len(TOTAL_EDGES)-1):
        m=donor&(ring<=i)
        w=(ring[keep]<=i).astype(float)
        if method=="isophote_then_model":
            n=np.bincount(bins[m],minlength=nb)
            w+=np.divide(n,nd,out=np.zeros(nb),where=nd>0)[bins[keep]]
        elif method=="symmetry_then_model":
            take=lookup[ref[m]]
            if np.any(take<0):
                raise ValueError("Reflection donor outside support")
            w+=np.bincount(take,minlength=len(ids))
        ff=fallback&(ring<=i)
        np.testing.assert_allclose(w.sum()+ff.sum(),(geom&(ring<=i)).sum(),rtol=0,atol=1e-8)
        L.append(w);F.append(ff)
    return np.asarray(L),F


def total10e_self_test():
    yy,xx=np.indices((181,181),dtype=float)
    e=xx-90.;n=yy-90.;r=np.hypot(e,n);geom=r<75.
    keep=geom&~((e>8)&(e<18)&(n>5)&(n<15))
    geometry=restoration_geometry(r,e,n,[0.,0.,1.,0.],1.)
    model=np.stack((.01*np.exp(-r/20.),.02*np.exp(-r/25.)),axis=-1)
    corrected=model.copy()
    corrected[...,0]+=.001*np.sin(e/8.)
    corrected[...,1]-=.002*np.cos(n/9.)
    corrected[~keep]=np.nan
    a=dict(corrected_ring_flux_nMgy=recovery_ring_sum(corrected,keep,geometry),
           model_diffuse_ring_flux_nMgy=recovery_ring_sum(model,keep,geometry))
    oracle=restore_aperture(geometry,keep,geom,corrected,model,a)
    for method in RESTORATION_METHODS:
        L,F=restoration_weights(geometry,keep,method)
        pred=L@corrected[keep]+np.array([model[m].sum(axis=0) for m in F])
        np.testing.assert_allclose(pred,oracle["methods"][method]["restored_cumulative_flux_nMgy"],rtol=1e-10,atol=1e-9)
        np.testing.assert_array_equal([m.sum() for m in F],np.cumsum(oracle["methods"][method]["model_ring_counts"]))
    return total10b_self_test()


def run_total10e(out,recovery,receipt,covariance,isophotes,groups,counts,area,east,north,rad,use,union,fine,
                 images,ivars,kernels,source,xy,jac,noise):
    from scipy.spatial.distance import cdist
    for old in (recovery,receipt,covariance,isophotes):
        for key in ("support_sha256","candidate_source","group_keys","counts"):
            np.testing.assert_equal(out[key],old[key])
        for key in ("raw_mean_nMgy_pix","formal_mean_variance","scales","skies"):
            np.testing.assert_equal(clean(out[key]),old[key])
    out["total10e_self_test_pass"]=total10e_self_test()
    nt=len(counts)
    ext=isophotes["sky07_external"]
    v=np.concatenate([np.asarray(out["formal_mean_variance"]).ravel()]+[np.asarray(ext[b]["variance"]) for b in FIT_BANDS])
    np.testing.assert_array_equal(v,covariance["total10b_data_variance_white"])
    gx=group_mean(east,groups,counts);gy=group_mean(north,groups,counts)
    pos=np.vstack([np.repeat(np.column_stack((gx,gy)),2,axis=0)]+
                  [np.asarray(ext[b]["design"])[:,1:]*100. for b in FIT_BANDS])
    band=np.concatenate([np.tile([0,1],nt)]+[np.full(len(ext[b]["data"]),j,int) for j,b in enumerate(FIT_BANDS)])
    same=band[:,None]==band[None,:]
    amplitude=noise[band,None]*noise[band][None,:]
    spatial=np.exp(-cdist(pos,pos)/33.536)
    coherent={"white_plus_group_independent":np.diag(noise[band]**2),
              "white_plus_exp33p5_rho0":amplitude*spatial*same,
              "white_plus_exp33p5_rho0p7":amplitude*spatial*np.where(same,1.,.7)}
    supports={"all":use,"outer_complement":use&~(union&~fine),"catalogue_complement":use&~union}
    results={}
    for name,n in (("elliptical_exp",1.),("elliptical_dev",4.)):
        key=name+":outer_profile:constant"
        ar=isophotes["isophote09_fits"][key]["constant"]
        g=np.asarray(ar["inner_node"]);fit=ar["fits"]["full"]
        info=covariance["total10b_fits"][key]["score_response"]
        if info["status"]!="CONDITIONAL_SCORE_RESPONSE":
            raise ValueError("Frozen score influence unavailable")
        A=np.asarray(info["influence"]);units=np.asarray(info["sky_units_nMgy_pix"])
        p=np.asarray(fit["parameters"]);sky=np.asarray(fit["sky_coefficients_nMgy_pix"]).ravel()
        z=np.r_[np.log(p).ravel(),fit["compact_flux_nMgy"],sky/units]
        np.testing.assert_allclose(z,info["parameters_scaled"],rtol=1e-10,atol=1e-12)
        qa,templates=finite_elliptical_template(use.shape,*xy,jac,source,n,kernels)
        if templates is None:
            raise ValueError("Frozen compact template blocked")
        block_template=np.column_stack([group_mean(im,groups,counts) for im in templates])
        np.testing.assert_allclose(block_template,receipt["compact_response"][name],rtol=1e-10,atol=1e-12)
        out["compact_response"][name]=block_template
        geometry=restoration_geometry(rad,east,north,g,area)
        rr,_=ellipse(east,north,g)
        nodes=np.arange(0,np.ceil(rr.max()*4)/4+.251,.25)
        def render(j,logp):
            return fftconvolve(np.interp(rr,nodes,sersic_intensity(nodes,*np.exp(logp))),kernels[FIT_BANDS[j]],mode="same")
        model=np.stack([render(j,np.log(p[j])) for j in range(2)],axis=-1)
        np.testing.assert_allclose(np.column_stack([group_mean(model[...,j],groups,counts) for j in range(2)]),
                                   fit["inner_mean_nMgy_pix"],rtol=1e-10,atol=1e-12)
        corrected=np.stack([images[b]-sky[j]-templates[j]*fit["compact_flux_nMgy"][j] for j,b in enumerate(FIT_BANDS)],axis=-1)
        # Native model derivatives only. Two steps allow an explicit check
        # on integrated missing-light sensitivity, not new nonlinear fits.
        derivatives=[]
        for step in (1e-5,5e-6):
            byband=[]
            for j in range(2):
                dp=[]
                for k in range(3):
                    delta=np.zeros(3);delta[k]=step
                    dp.append((render(j,np.log(p[j])+delta)-render(j,np.log(p[j])-delta))/(2*step))
                byband.append(dp)
            derivatives.append(byband)
        rows={}
        for support,keep in supports.items():
            prior=receipt["total10c_restoration"][key]["sersic"]["supports"][support]
            ids=groups[keep]
            rows[support]={}
            for method in RESTORATION_METHODS:
                old=prior["methods"][method]
                L,F=restoration_weights(geometry,keep,method)
                pred=L@corrected[keep]+np.array([model[m].sum(axis=0) for m in F])
                np.testing.assert_allclose(pred,old["restored_cumulative_flux_nMgy"],rtol=1e-10,atol=1e-9)
                np.testing.assert_array_equal([m.sum() for m in F],np.cumsum(old["model_ring_counts"]))
                V=np.zeros((16,16));W=np.zeros((16,len(v)));M=np.zeros_like(W);B=np.zeros((16,10))
                H=np.zeros_like(B);H2=np.zeros_like(B)
                for j,b in enumerate(FIT_BANDS):
                    variance=1./ivars[b][keep]
                    V[j::2,j::2]=(L*variance)@L.T
                    for i,w in enumerate(L):
                        k=2*i+j
                        W[k,j:2*nt:2]=np.bincount(ids,weights=w*variance,minlength=nt)/counts
                        M[k,j:2*nt:2]=np.bincount(ids,weights=w,minlength=nt)
                        B[k,6+j]=w@templates[j][keep]
                        B[k,8+j]=w.sum()*units[j]
                        H[k,3*j:3*j+3]=[im[F[i]].sum() for im in derivatives[0][j]]
                        H2[k,3*j:3*j+3]=[im[F[i]].sum() for im in derivatives[1][j]]
                np.testing.assert_allclose(H,H2,rtol=1e-5,atol=1e-6)
                # F_rest = L D - L(compact+sky) + F_missing(theta)
                # Thus the net subtraction derivative is B-H, including
                # all overlap/cross terms with the original score data.
                cov=aperture_covariance_propagation(V,W,v,A,B-H,M,coherent)
                if support=="all" and not np.any(F[-1]):
                    previous=covariance["total10b_fits"][key]["supports"]["all"]["covariance_nMgy2"]
                    for label,C in cov.items():
                        np.testing.assert_allclose(C,previous[label],rtol=1e-9,atol=1e-8)
                summaries={}
                for label,C in cov.items():
                    if label in ("raw_correction_cross_white","fitted_correction_white"):
                        continue
                    sd=np.sqrt(np.maximum(np.diag(C),0.)).reshape(8,2)
                    mag=[];color=[]
                    for i,flux in enumerate(pred):
                        good=flux>0
                        mag.append([float(2.5/np.log(10)*sd[i,j]/flux[j]) if good[j] else None for j in range(2)])
                        if np.all(good):
                            grad=2.5/np.log(10)*np.array([-1/flux[0],1/flux[1]])
                            color.append(float(np.sqrt(max(0.,grad@C[2*i:2*i+2,2*i:2*i+2]@grad))))
                        else:
                            color.append(None)
                    summaries[label]=dict(flux_sd_nMgy=sd,linearized_mag_sd=mag,linearized_color_sd_mag=color)
                rows[support][method]=dict(status="CONDITIONAL_NOT_CALIBRATED",restored_cumulative_flux_nMgy=pred,
                       raw_fitdata_cross_white=W,aperture_group_weights=M,subtraction_jacobian=B,
                       fallback_galaxy_jacobian=H,net_subtraction_jacobian=B-H,
                       max_derivative_step_change=float(np.max(abs(H-H2))),
                       donor_weight_sum=L.sum(axis=1),donor_weight_squared_sum=np.sum(L**2,axis=1),
                       covariance_nMgy2=cov,summary=summaries)
                print("TOTAL-10e",name,support,method,flush=True)
        results[key]=rows
    if sum(len(r) for q in results.values() for r in q.values())!=18:
        raise ValueError("Restored covariance census differs")
    out.update(total10e_status="DIAGNOSTIC_NOT_ADOPTED",total10e_fits=results,n_total10e_cases=18,
               total10e_data_variance_white=v,
               total10e_policy="Conditional fixed-geometry single Sersic EXP/DEV, exact 10c full-aperture restoration and frozen 10b score influence. Explicit cumulative weights on retained native donors, including repeated use and donors outside smaller apertures; fallback PSF model derivative in six log diffuse parameters, two finite-difference steps. Net correction B-H, exact pixel/fit overlap and reused 10b coherent group stresses. No new IVAR for reconstructed pixels, no geometry, PSF, model-family, donor-selection, membership or independent-field uncertainty. Only two Sersic fits, no flexible-profile covariance. No calibrated covariance, asymptotic inference or science adoption.",
               independent_validation=False)


# TOTAL-10f: conditional full-covariance growth-curve extrapolation.
TOTAL10E_SHA="37e654067f59d46a423f2e10cfbd5ae96492ed0691ecdedf26841454b919e0d8"
COG_COVARIANCES=("corrected_white","white_plus_exp33p5_rho0p7")
COG_LIMITS=(60.,75.)
COG_OUTER_SCALES=(None,50.,80.)


def growth_curve_gls(flux,covariance,response,q,area,limit,outer_re,initial):
    """Fit signed aperture fluxes with full covariance, not magnitudes.

    response[j] = (radial nodes, cumulative native PSF aperture operator).
    No additional sky parameter: its local fitted uncertainty was already
    propagated in TOTAL-10e. Conditional GLS diagnostic, not independent
    evidence from model-restored data or calibrated confidence intervals.
    """
    from scipy.linalg import cholesky,solve_triangular
    flux=np.asarray(flux,float);C=np.asarray(covariance,float)
    radii=TOTAL_EDGES[1:];m=int(np.sum(radii<=limit))
    if limit not in COG_LIMITS or outer_re not in COG_OUTER_SCALES or flux.shape!=(8,2) or C.shape!=(16,16):
        raise ValueError("Invalid growth-curve inputs")
    if not np.isfinite(flux).all() or not np.isfinite(C).all() or not np.allclose(C,C.T,rtol=1e-10,atol=1e-10):
        raise ValueError("Invalid growth-curve covariance")
    y=flux[:m].ravel();C=C[:2*m,:2*m]
    # Adjacent cumulative differences give nonoverlapping radial shells.
    # Their noise remains correlated; no diagonal approximation here.
    T=np.eye(2*m)
    T[2:,:-2]-=np.eye(2*m-2)
    Cr=T@C@T.T
    try:
        L=cholesky(Cr,lower=True)
        Lc=cholesky(C,lower=True)
    except np.linalg.LinAlgError:
        return dict(status="BLOCKED_COVARIANCE")
    npar=6 if outer_re is None else 8
    has=outer_re is not None
    def unpack(z):
        p=np.exp(z[:6].reshape(2,3))
        # Parameter p is [total flux, profile scale, Sersic n].
        amp=100.*z[6:8] if has else np.zeros(2)
        return p,amp
    def forward(z):
        p,amp=unpack(z)
        columns=[]
        for j,(nodes,R) in enumerate(response):
            F,re,n=p[j]
            i0=F/total(1.,re,n,q,area)
            v=sersic_intensity(nodes,i0,re,n)
            if has:
                v=v+amp[j]*structure_basis(nodes,outer_re,q,area)
            columns.append(R@v)
        return np.column_stack(columns)
    def residual(z):
        r=forward(z)[:m].ravel()-y
        return solve_triangular(L,T@r,lower=True)
    lo=np.r_[np.log([.01,5.,.35]*2),[0.,0.] if has else []]
    hi=np.r_[np.log([1e5,120.,4.]*2),[10.,10.] if has else []]
    initial=np.asarray(initial,float)
    starts=[initial,np.column_stack((np.maximum(flux[m-1],1.),[20.,35.],[1.,1.]))]
    trials=[]
    for p0 in starts:
        for fraction in ((0.,.20) if has else (0.,)):
            z=np.r_[np.log(p0).ravel(),p0[:,0]*fraction/100. if has else []]
            z=np.clip(z,lo+1e-9,hi-1e-9)
            trials.append(least_squares(residual,z,bounds=(lo,hi),x_scale="jac",
                max_nfev=500,ftol=1e-10,xtol=1e-10,gtol=1e-10))
    f=min(trials,key=lambda a:a.cost)
    p,amp=unpack(f.x);pred=forward(f.x);res=pred[:m].ravel()-y
    loss=float(2*f.cost)
    direct=solve_triangular(Lc,res,lower=True)
    np.testing.assert_allclose(loss,direct@direct,rtol=1e-8,atol=1e-8)
    np.testing.assert_allclose(loss,residual(f.x)@residual(f.x),rtol=1e-10,atol=1e-10)
    norm=np.linalg.norm(f.jac,axis=0)
    J=f.jac/np.maximum(norm,1e-30)
    singular=np.linalg.svd(J,compute_uv=False)
    rank=int(np.linalg.matrix_rank(J))
    cond=float(singular[0]/singular[-1]) if singular[-1]>0 else None
    near=(np.minimum(f.x-lo,hi-f.x)<1e-5)|(f.active_mask!=0)
    good=bool(f.success and rank==npar and not near[:6].any() and not (has and np.any(near[6:]&(amp>1.))))
    Ftot=p[:,0]+amp
    outer_fraction=amp/Ftot
    extra=Ftot-pred[m-1]
    obs_extra=Ftot-flux[m-1]
    # Tail relative to the predicted convolved aperture includes PSF
    # transfer and the aperture/fit geometry difference. It is not a
    # direct observation of the exterior and is not added twice.
    own=np.column_stack([p[j,0]*gammainc(2*p[j,2],gammaincinv(2*p[j,2],.5)*(radii/p[j,1])**(1/p[j,2])) for j in range(2)])
    if has:
        own+=gammainc(2.,gammaincinv(2.,.5)*radii/outer_re)[:,None]*amp
    info=dict(status="DIAGNOSTIC_NOT_ADOPTED" if good else "BLOCKED_FIT",
              success=bool(f.success),n_parameters=npar,jacobian_rank=rank,scaled_condition=cond,
              scaled_singular_values=singular,active_or_near_bounds=near,
              limit_arcsec=limit,outer_re_arcsec=outer_re,parameters_total_re_n=p,outer_flux_nMgy=amp,
              outer_fraction=outer_fraction,total_flux_nMgy=Ftot,total_AB=22.5-2.5*np.log10(Ftot),
              predicted_cumulative_flux_nMgy=pred,observed_cumulative_flux_nMgy=flux,
              intrinsic_enclosed_at_own_geometry_nMgy=own,
              observed_aperture_flux_at_limit_nMgy=flux[m-1],
              predicted_aperture_flux_at_limit_nMgy=pred[m-1],
              extrapolation_model_tail_nMgy=extra,extrapolation_model_tail_fraction=extra/Ftot,
              intrinsic_outer_tail_at_own_geometry_nMgy=Ftot-own[m-1],
              asymptote_minus_observed_nMgy=obs_extra,
              cumulative_residual_nMgy=flux-pred,objective=loss,
              direct_cumulative_objective=float(direct@direct),
              all_start_objectives=[float(2*a.cost) for a in trials],
              all_start_success=[bool(a.success) for a in trials],
              covariance_condition=float(np.linalg.cond(C)),ring_covariance_condition=float(np.linalg.cond(Cr)),
              conditional_linear_covariance_status="BLOCKED_BOUNDARY_OR_CONDITION")
    # Local GLS curvature only. No residual variance rescaling and no
    # Gaussian interval for active nonnegative outer-component boundary.
    if good and not near.any() and cond is not None and cond<1e6:
        # SVD on column-scaled Jacobian, then restore parameter units.
        _,sv,vt=np.linalg.svd(J,full_matrices=False)
        inv=(vt.T/sv**2)@vt
        Cp=inv/norm[:,None]/norm[None,:]
        G=np.zeros((2,npar))
        G[0,0]=p[0,0];G[1,3]=p[1,0]
        if has:
            G[0,6]=100.;G[1,7]=100.
        Cf=G@Cp@G.T
        D=np.diag(-2.5/np.log(10)/Ftot)
        Cm=D@Cf@D.T
        color=np.array([1.,-1.])
        info.update(conditional_linear_covariance_status="CONDITIONAL_NOT_CALIBRATED",
                    parameter_covariance=Cp,total_flux_covariance_nMgy2=Cf,
                    total_mag_covariance=Cm,total_mag_sd=np.sqrt(np.maximum(np.diag(Cm),0.)),
                    total_color_sd=float(np.sqrt(max(0.,color@Cm@color))))
    return info


def total10f_self_test():
    # Analytic radial quadrature oracle with correlated gr aperture noise.
    # Independent forward quadrature, no actual BK5N observations.
    q=.67;area=.262**2
    nodes=np.arange(.125,75.,.25)
    R=np.array([(nodes<r)*nodes*.25*2*np.pi*q/area for r in TOTAL_EDGES[1:]])
    p=np.array([[150.,24.,.75],[260.,27.,.9]])
    y=np.column_stack([R@sersic_intensity(nodes,F/total(1.,re,n,q,area),re,n) for F,re,n in p])
    T=np.kron(np.tril(np.ones((8,8))),np.eye(2))
    C=T@np.kron(np.eye(8),np.array([[.4,.15],[.15,.7]]))@T.T
    f=growth_curve_gls(y,C,[(nodes,R)]*2,q,area,75.,None,np.array([[140.,20.,1.],[250.,30.,1.]]))
    assert f["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(f["parameters_total_re_n"],p,rtol=1e-6,atol=1e-7)
    assert f["conditional_linear_covariance_status"]=="CONDITIONAL_NOT_CALIBRATED"
    amp=np.array([15.,25.])
    y2=y+np.column_stack([R@structure_basis(nodes,50.,q,area)*v for v in amp])
    f=growth_curve_gls(y2,C,[(nodes,R)]*2,q,area,75.,50.,p)
    assert f["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(f["total_flux_nMgy"],p[:,0]+amp,rtol=1e-5,atol=1e-5)
    return True


def run_total10f(out,previous,restored,isophotes,groups,counts,area,east,north,rad,use,union,fine,kernels):
    for old in (previous,restored,isophotes):
        for key in ("support_sha256","candidate_source","group_keys","counts"):
            np.testing.assert_equal(out[key],old[key])
        for key in ("raw_mean_nMgy_pix","formal_mean_variance","scales","skies"):
            np.testing.assert_equal(clean(out[key]),old[key])
    out["total10f_self_test_pass"]=total10f_self_test()
    geom=rad<TOTAL_EDGES[-1]
    ring=np.searchsorted(TOTAL_EDGES,rad,side="right")-1
    gg=np.full(rad.shape,-1,int);gg[geom]=ring[geom]
    gc=np.bincount(gg[geom],minlength=8)
    np.testing.assert_array_equal(gc,restored["total10a_measurements"]["all"]["geometric_ring_counts"])
    ops=[native_geometry_adjoint(gg,gc,kernels[b],east,north) for b in FIT_BANDS]
    supports={"outer_complement":use&~(union&~fine),"catalogue_complement":use&~union}
    results={}
    for name in ("elliptical_exp","elliptical_dev"):
        key=name+":outer_profile:constant"
        ar=isophotes["isophote09_fits"][key]["constant"]
        g=np.asarray(ar["inner_node"]);old=ar["fits"]["full"]
        out["compact_response"][name]=np.asarray(restored["compact_response"][name])
        rr,_=ellipse(east,north,g)
        geometry=restoration_geometry(rad,east,north,g,area)
        response=[];reference_model=[]
        p=np.asarray(old["parameters"])
        start=np.column_stack(([total(*v,g[2],area) for v in p],p[:,1:]))
        for j,b in enumerate(FIT_BANDS):
            nodes,R=radialize_adjoint(ops[j],g)
            C=np.cumsum(R*gc[:,None],axis=0)
            response.append((nodes,C))
            direct=fftconvolve(np.interp(rr,nodes,sersic_intensity(nodes,*p[j])),kernels[b],mode="same")
            reference_model.append(direct)
            np.testing.assert_allclose(np.diff(np.r_[0.,C@sersic_intensity(nodes,*p[j])]),
                np.bincount(ring[geom],weights=direct[geom],minlength=8),rtol=1e-10,atol=1e-9)
        reference_model=np.stack(reference_model,axis=-1)
        full=np.cumsum(recovery_ring_sum(reference_model,geom,geometry),axis=0)
        rows={}
        for support,keep in supports.items():
            rows[support]={}
            prior=restored["total10c_restoration"][key]["sersic"]["supports"][support]
            np.testing.assert_allclose(full,np.cumsum(prior["model_full_ring_flux_nMgy"],axis=0),rtol=1e-10,atol=1e-9)
            for method in RESTORATION_METHODS:
                archived=previous["total10e_fits"][key][support][method]
                if archived["status"]!="CONDITIONAL_NOT_CALIBRATED":
                    raise ValueError("Frozen restored covariance unavailable")
                y=np.asarray(archived["restored_cumulative_flux_nMgy"])
                np.testing.assert_allclose(y,prior["methods"][method]["restored_cumulative_flux_nMgy"],rtol=1e-10,atol=1e-9)
                L,F=restoration_weights(geometry,keep,method)
                mock=L@reference_model[keep]+np.array([reference_model[m].sum(axis=0) for m in F])
                # Quantify donor transfer bias on the old smooth profile,
                # not a data-dependent correction of the observed curve.
                rec=dict(reference_model_cumulative_flux_nMgy=full,
                         reference_restoration_bias_nMgy=mock-full,fits={})
                rows[support][method]=rec
                for covlabel in COG_COVARIANCES:
                    C=np.asarray(archived["covariance_nMgy2"][covlabel])
                    for limit in COG_LIMITS:
                        for outer in COG_OUTER_SCALES:
                            label=covlabel+":"+str(int(limit))+":"+("single" if outer is None else "outer_"+str(int(outer)))
                            fit=growth_curve_gls(y,C,response,g[2],area,limit,outer,start)
                            rec["fits"][label]=fit
                            print("TOTAL-10f",name,support,method,label,fit["status"],flush=True)
        results[key]=dict(geometry_node=g,supports=rows)
    fits=[f for q in results.values() for sup in q["supports"].values() for rec in sup.values() for f in rec["fits"].values()]
    if len(fits)!=144:
        raise ValueError("Growth-curve experiment census differs")
    out.update(total10f_status="DIAGNOSTIC_NOT_ADOPTED",total10f_fits=results,n_total10f_attempts=len(fits),
               total10f_status_counts={k:sum(f["status"]==k for f in fits) for k in sorted({f["status"] for f in fits})},
               total10f_policy="Conditional GLS in signed linear fluxes, full covariance in differenced rings; exact quadratic replay in cumulative coordinates. Native PSF full geometric P4 pixel-center aperture predictions at fixed per-morphology geometry; compare two clean supports, three restoration methods, corrected-white and exp33.536 rho.7 stress, max radius60/75, single Sersic or Sersic plus fixed Re50/80 nonnegative exponential, 144 fits. Old full-data Sersic start plus generic start, no independent validation. No new sky parameter, no double-counting sky uncertainty. Report finite-aperture measured and predicted flux, conditional model exterior correction, analytic intrinsic total, intrinsic tail at own geometry, donor-transfer bias on old model; local GLS curvature only if interior and well-conditioned, no calibrated interval or physical halo detection. Restored data depend on previous fit and covariance is conditional; model choice and extrapolation are not independently validated.",
               independent_validation=False)


# CCD-11a: strict admission and synthetic multi-native-exposure operator.
TOTAL10F_SHA="82e303ff375228c8e91a6bde8de4f5e17a6f17a9cb681ac8070b8b76ab50cd41"
CCD_STAR_SCALE_SHA="efc0aeec7e982442ec9a2be79fb90863dc7db9cde3c68cf8876c68b8f013a7cd"


def ccd11_joint_self_test():
    """One common angular profile, separate native PSFs/areas/zero points/skies.

    Known relative scales are essential: free total flux and free absolute
    scales have an exact multiplicative degeneracy. No data resampling.
    """
    truth=np.array([180.,23.,.83])
    node=np.array([1.7,-2.1,.68,-37.])
    skies=np.array([.00031,-.00022]) # native counts/s/pixel
    cases=((.80,0.,1.4,2.4,241,251),(.70,19.,2.2,.65,301,291))
    inputs=[];inventory=[]
    for j,(scale,angle,fwhm,factor,ny,nx) in enumerate(cases):
        yy,xx=np.indices((ny,nx),dtype=float)
        x=(xx-(nx-1)/2.-.23)*scale
        y=(yy-(ny-1)/2.+.37)*scale
        a=np.deg2rad(angle)
        east=x*np.cos(a)-y*np.sin(a);north=x*np.sin(a)+y*np.cos(a)
        rad,_=ellipse(east,north,node)
        circ=np.hypot(east,north)
        use=((rad<45.)|((circ>=75.)&(circ<88.)))&((xx+2*yy)%7!=0)
        use&=~((east>12.)&(east<20.)&(north>7.)&(north<16.))
        key=np.column_stack(((yy[use]//12).astype(int),(xx[use]//12).astype(int),
                             (rad[use]>=45.).astype(int)))
        _,inv=np.unique(key,axis=0,return_inverse=True)
        groups=np.full(use.shape,-1,int);groups[use]=inv
        counts=np.bincount(inv)
        width=fwhm/(2*np.sqrt(2*np.log(2))*scale)
        kx=np.arange(-int(np.ceil(5*width)),int(np.ceil(5*width))+1)
        k=np.exp(-.5*(kx[:,None]**2+kx[None,:]**2)/width**2);k/=k.sum()
        nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
        R=response_matrix(rad,nodes,groups,counts,k)
        area=scale**2
        F,re,n=truth
        i0=F/total(1.,re,n,node[2],area)
        model=sersic_intensity(nodes,i0,re,n)
        image=fftconvolve(np.interp(rad,nodes,model),k,mode="same")/factor+skies[j]
        data=group_mean(image,groups,counts)
        np.testing.assert_allclose(data,R@model/factor+skies[j],rtol=1e-10,atol=1e-12)
        inputs.append((nodes,R,area,factor,data))
        inventory.append(dict(pixel_scale_arcsec=scale,rotation_deg=angle,psf_fwhm_arcsec=fwhm,
                              nMgy_per_count_per_second=factor,n_pixels=int(use.sum()),n_groups=len(counts)))
    def objective(z):
        F,re,n=np.exp(z[:3])
        return np.concatenate([(R@sersic_intensity(nodes,F/total(1.,re,n,node[2],area),re,n)/factor
                       +z[3+j]*.001-y)/.001 for j,(nodes,R,area,factor,y) in enumerate(inputs)])
    fit=least_squares(objective,np.r_[np.log([130.,30.,1.]),0.,0.],
                      bounds=(np.r_[np.log([.01,5.,.35]),-np.inf,-np.inf],
                              np.r_[np.log([1e5,120.,4.]),np.inf,np.inf]),
                      x_scale="jac",ftol=1e-11,xtol=1e-11,gtol=1e-11,max_nfev=300)
    J=fit.jac/np.maximum(np.linalg.norm(fit.jac,axis=0),1e-30)
    assert fit.success and np.linalg.matrix_rank(J)==5 and not np.any(fit.active_mask)
    np.testing.assert_allclose(np.exp(fit.x[:3]),truth,rtol=1e-6,atol=1e-7)
    np.testing.assert_allclose(fit.x[3:]*.001,skies,atol=1e-10)
    # Exact scale gauge: changing F and both conversion factors by the
    # same multiplier leaves every predicted count-rate unchanged.
    for nodes,R,area,factor,y in inputs:
        re,n=truth[1:]
        v=R@sersic_intensity(nodes,truth[0]/total(1.,re,n,node[2],area),re,n)/factor
        w=R@sersic_intensity(nodes,2*truth[0]/total(1.,re,n,node[2],area),re,n)/(2*factor)
        np.testing.assert_allclose(v,w,rtol=1e-12,atol=1e-12)
    return dict(pass_=True,exposures=inventory,truth_total_re_n=truth,recovered_total_re_n=np.exp(fit.x[:3]),
                truth_sky_counts_per_s=skies,recovered_sky_counts_per_s=fit.x[3:]*.001,
                objective=float(2*fit.cost),rank=int(np.linalg.matrix_rank(J)),
                absolute_scale_gauge_test_pass=True)


def ccd11_main():
    from benchmark_bk5n_ccd_download import digest,frozen,LINEAGE_SHA
    from benchmark_bk5n_ccd_matched import CCD_SHA,SCENE_SHA,sky_geometry,compare_wcs
    from benchmark_bk5n_ccd_multiexposure import MULTI_SHA,SPATIAL_SHA,EXP_IDS,read_product
    from benchmark_bk5n_ccd_star_scale import DETECTOR_SHA
    from astropy.wcs import WCS
    p=argparse.ArgumentParser(description="CCD-11a strict admission; no real galaxy fit or quarantine access")
    p.add_argument("--ccd11-preflight",action="store_true",required=True)
    for name in ("directory","asymptotic-report","lineage-report","ccd-report","multiexposure-report","star-scale-report"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True);repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):
        raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_ccd_multiexposure.py")!="eaff36b2ef446d03453b4496c24f03ee5371976f":
        raise ValueError("Frozen strict reader differs")
    if digest(a.asymptotic_report)!=TOTAL10F_SHA or digest(a.multiexposure_report)!=MULTI_SHA:
        raise ValueError("Frozen archive differs")
    tot=read(a.asymptotic_report,"joint-scene.json")
    if (tot["git_commit"]!="637ab5e9eb0d21c96e01618336421ddd2329b4b2" or tot["git_dirty"]
            or not tot["originals_unchanged"] or not tot["total10f_self_test_pass"]
            or tot["n_total10f_attempts"]!=144 or tot["science_adopted"]
            or tot["covariance_calibrated"] or tot["geometry_adopted"] or tot["masked_flux_reconstructed"]):
        raise ValueError("Unexpected TOTAL-10f lineage")
    lineage=frozen(a.lineage_report,LINEAGE_SHA)
    ccd=frozen(a.ccd_report,CCD_SHA)
    stars=frozen(a.star_scale_report,CCD_STAR_SCALE_SHA)
    with zipfile.ZipFile(a.multiexposure_report) as z:
        if z.testzip() is not None:
            raise ValueError("Multiexposure CRC failure")
        multi=json.loads(z.read("ccd-multiexposure.json"))
        if hashlib.sha256(z.read("native-center-samples.npz")).hexdigest()!=multi["npz_sha256"]:
            raise ValueError("Multiexposure NPZ digest mismatch")
    if (multi["science_adopted"] or multi["quarantine_used"] or multi["failures"]
            or not multi["originals_unchanged"] or not multi["replay_77275_pass"]
            or multi["parent_sha256"]!=dict(ccd=CCD_SHA,lineage=LINEAGE_SHA,download=DOWNLOAD_SHA,
                                           scene=SCENE_SHA,spatial=SPATIAL_SHA)
            or stars["science_adopted"] or stars["quarantine_used"] or stars["calibration_adopted"]
            or not stars["originals_unchanged"]
            or stars["parent_sha256"]!=dict(ccd=CCD_SHA,lineage=LINEAGE_SHA,download=DOWNLOAD_SHA,
                                           scene=SCENE_SHA,detector=DETECTOR_SHA)):
        raise ValueError("Unexpected CCD diagnostic parents")
    synth=ccd11_joint_self_test()
    rows={str(r["expnum"]):r for r in lineage["samples"]["dr11/1508p682"]["rows"]
          if r["filter"]=="z" and str(r["expnum"]) in EXP_IDS}
    if set(rows)!=set(EXP_IDS):
        raise ValueError("Frozen exposure census differs")
    result={};checked={}
    node=np.asarray(tot["total10f_fits"]["elliptical_dev:outer_profile:constant"]["geometry_node"])
    for exp in EXP_IDS:
        triplet=ccd["triplets"][exp]
        items={v["role"]:v for v in ccd["results"] if v["expnum"]==exp}
        roles={k:v["status"] for k,v in items.items()}
        record=dict(role_status=roles,triplet_bytes_verified=bool(triplet["bytes_verified"]),
                    native_shape_verified=bool(triplet["same_selected_hdu_shape"]),filter="z",
                    relative_scale_adopted=False,psf_adopted=False)
        result[exp]=record
        if not (triplet["bytes_verified"] and triplet["same_selected_hdu_shape"] and
                set(roles)=={"ooi","oow","ood"} and all(x=="ARCHIVE_BYTES_VERIFIED" for x in roles.values())):
            record["status"]="HOLD_INCOMPLETE_VERIFIED_TRIPLET"
            continue
        row=rows[exp];arrays={};headers={}
        for role,item in items.items():
            src=root/item["relative_path"]
            if src.is_symlink() or not src.is_file() or digest(src)!=item["sha256"]:
                raise ValueError("Strict archive SHA-256 mismatch")
            arrays[role],headers[role],_=read_product(src,row,item)
            checked[item["relative_path"]]=item["sha256"]
        im,wt,dq=(arrays[k] for k in ("ooi","oow","ood"))
        w=WCS(headers["ooi"]).celestial
        for role in ("oow","ood"):
            if compare_wcs(w,headers[role],im.shape)["status"]!="MATCH":
                raise ValueError("Strict exposure auxiliary WCS mismatch")
        window,center,area,east,north,r=sky_geometry(w,im.shape)
        x0,y0,x1,y1=window;sl=np.s_[y0:y1,x0:x1]
        valid=np.isfinite(im[sl])&np.isfinite(wt[sl])&(wt[sl]>0)&(dq[sl]==0)
        yy,xx=np.mgrid[y0:y1,x0:x1]
        ny,nx=im.shape
        edge=np.minimum(np.minimum(xx,nx-1-xx),np.minimum(yy,ny-1-yy))
        rad,_=ellipse(east,north,node)
        target=rad<75.
        # Coverage only, no sky measurement, no unverified DQ use.
        guard_results={}
        for guard in (0,64,128):
            safe=valid&(edge>=guard)
            target_keep=safe&target
            sky_keep=safe&(r>=120.)&(r<=210.)
            rings=[]
            for lo,hi in zip(TOTAL_EDGES[:-1],TOTAL_EDGES[1:]):
                geom=(rad>=lo)&(rad<hi)
                rings.append(dict(lo=float(lo),hi=float(hi),sampled_detector_pixels=int(geom.sum()),
                                  strict_pixels=int((geom&safe).sum())))
            guard_results[str(guard)]=dict(target_sampled_pixels=int(target.sum()),target_strict_pixels=int(target_keep.sum()),
                                          sky_strict_pixels_before_catalogue_veto=int(sky_keep.sum()),rings=rings)
        # This is not a full geometric coverage fraction: detector edges
        # can truncate the aperture before the native pixel census.
        record.update(status="STRICT_BYTES_AND_NATIVE_MASK_ONLY",window_xyxy=window,
                      center_xy=center,pixel_area_arcsec2=area,guard_census=guard_results,
                      conditional_catalogue_zero_point=float(row["ccdzpt"]),
                      target_geometry_node=node)
        del arrays,headers,im,wt,dq
    eligible=[k for k,v in result.items() if v["status"]=="STRICT_BYTES_AND_NATIVE_MASK_ONLY"]
    if eligible!=["77275"]:
        raise ValueError("Unexpected strict exposure census")
    for rel,expected in checked.items():
        if digest(root/rel)!=expected:
            raise RuntimeError("Strict archive original changed")
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:
        raise RuntimeError("Checkout changed")
    out=dict(status="HOLD_REAL_MULTIEXPOSURE",science_adopted=False,geometry_adopted=False,
             covariance_calibrated=False,calibration_adopted=False,quarantine_used=False,
             originals_unchanged=True,git_commit=commit,git_dirty=False,
             parent_sha256=dict(asymptotic=TOTAL10F_SHA,ccd=CCD_SHA,lineage=LINEAGE_SHA,
                                multiexposure=MULTI_SHA,star_scale=CCD_STAR_SCALE_SHA),
             synthetic_joint_operator=synth,exposures=result,strict_exposures=eligible,
             star_scale_comparisons={k:dict(n=v["n"],status=v["status"]) for k,v in stars["comparisons"].items()},
             blockers=["Only one fully verified z triplet","No verified relative scale adopted",
                       "No measured per-exposure PSF adopted","No native g/r exposure acquisition in this receipt"],
             checked_strict_original_sha256=checked,
             policy="No network or quarantine reads. Exact verified triplet replay and DQ=0 positive IVAR support census on strict z exposure; geometric counts are detector-sampled only, sky counts before catalogue veto. Synthetic two native grids with different known PSFs, pixel areas and photometric scales; common angular Sersic and separate native skies. No real flux inference, no z adoption or independent validation.")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"ccd-11a-native-preflight-{stamp}.json"
    with dest.open("x",encoding="utf-8") as f:
        json.dump(clean(out),f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0


# CCD-11b: strict single-exposure stellar PSF and external sky diagnostic.
CCD11A_SHA="ea9310b593727330e4549b426d2d0fcca61ec542ca64e526bbce32ad8db715df"


def ccd11_psf_shape(x,y,dx,dy,width,beta,order=4):
    """Circular continuous core integrated over native unit pixels."""
    v=np.zeros_like(x,dtype=float)
    for a in (np.arange(order)+.5)/order-.5:
        for b in (np.arange(order)+.5)/order-.5:
            r2=((x+a-dx)**2+(y+b-dy)**2)/width**2
            v+=np.exp(-.5*r2) if beta is None else (1.+r2)**(-beta)
    return v/order**2


def ccd11_star_fit(x,y,data,ivar,core,kind,fixed=None):
    """Signed native samples; profile family, flux and sky remain conditional."""
    if kind not in ("gaussian","moffat"):
        raise ValueError("Invalid stellar core family")
    scale=max(float(np.max(data[core])-np.median(data[~core])),1e-12)
    if not np.isfinite(scale) or scale<=0:
        return dict(status="BLOCKED_SIGNAL")
    sig=1./np.sqrt(ivar)/scale
    y0=data/scale
    b0=float(np.median(y0[~core]))
    def unpack(z):
        width=np.exp(z[4]) if fixed is None else fixed[0]
        beta=(np.exp(z[5]) if fixed is None else fixed[1]) if kind=="moffat" else None
        return width,beta
    def predict(z,order=4):
        width,beta=unpack(z)
        return np.exp(z[0])*ccd11_psf_shape(x,y,z[1],z[2],width,beta,order)+z[3]
    def residual(z):
        return (predict(z)-y0)/sig
    start=[0.,0.,0.,b0];lo=[-15.,-2.,-2.,-np.inf];hi=[10.,2.,2.,np.inf]
    if fixed is None:
        start.append(np.log(2. if kind=="gaussian" else 3.))
        lo.append(np.log(.5));hi.append(np.log(15.))
        if kind=="moffat":
            start.append(np.log(3.));lo.append(np.log(1.05));hi.append(np.log(12.))
    f=least_squares(residual,start,bounds=(lo,hi),loss="soft_l1",f_scale=2.,
                    x_scale="jac",max_nfev=250,ftol=1e-9,xtol=1e-9,gtol=1e-9)
    z=f.x;width,beta=unpack(z)
    J=f.jac/np.maximum(np.linalg.norm(f.jac,axis=0),1e-30)
    rank=int(np.linalg.matrix_rank(J))
    boundary=bool(np.any(f.active_mask) or np.any(np.minimum(z-np.asarray(lo),np.asarray(hi)-z)<1e-5))
    good=bool(f.success and rank==len(z) and not boundary)
    amp=np.exp(z[0])*scale
    fwhm=2*width*np.sqrt(2*np.log(2)) if beta is None else 2*width*np.sqrt(2**(1/beta)-1)
    r=residual(z)
    # Finite-stamp sampled core; analytic infinite-wing flux is deliberately
    # not used for calibration or PSF selection.
    p4=predict(z);p8=predict(z,8)
    return dict(status="DIAGNOSTIC_NOT_ADOPTED" if good else "BLOCKED_FIT",success=bool(f.success),
                rank=rank,n_parameters=len(z),boundary=boundary,width_pix=width,beta=beta,
                continuous_fwhm_pix=fwhm,centroid_shift_pix=z[1:3],peak_counts_per_s=amp,
                sky_counts_per_s_pix=z[3]*scale,objective=float(2*f.cost),
                core_mean_abs_standardized=float(np.mean(abs(r[core]))),
                core_rms_standardized=float(np.sqrt(np.mean(r[core]**2))),
                core_signed_residual_counts_per_s=float(np.sum(-r[core]*sig[core]*scale)),
                core_model_flux_counts_per_s=float(np.sum((p4[core]-z[3])*scale)),
                integration_4_vs_8_max_relative_peak=float(np.max(abs(p4-p8))/np.exp(z[0])))


def ccd11_sky_models(blocks):
    """Constant and affine signed block-mean fits, held-out quadrants."""
    y=np.array([v["mean"] for v in blocks],float)
    xy=np.array([[v["east"],v["north"]] for v in blocks],float).reshape(-1,2)
    quadrant=np.array([v["quadrant"] for v in blocks],int)
    result={}
    for tag in ("full","0","1","2","3"):
        train=np.ones(len(y),bool) if tag=="full" else quadrant!=int(tag)
        test=~train
        rows={}
        for name,k in (("constant",1),("plane",3)):
            X=np.column_stack((np.ones(len(y)),xy/100.))[:,:k]
            if train.sum()<max(8,k+2) or np.linalg.matrix_rank(X[train])<k:
                rows[name]=dict(status="BLOCKED_SKY_SUPPORT")
                continue
            med=np.median(y[train])
            noise=max(float(1.4826*np.median(abs(y[train]-med))),1e-10)
            start=np.r_[med,np.zeros(k-1)]/noise
            f=least_squares(lambda z:X[train]@z-y[train]/noise,start,
                            loss="soft_l1",f_scale=2.,x_scale="jac")
            coef=f.x*noise;r=y-X@coef
            rows[name]=dict(status="DIAGNOSTIC_NOT_ADOPTED" if f.success else "BLOCKED_FIT",
                            coefficients_counts_per_s_pix=coef,training_scale_counts_per_s_pix=noise,
                            n_train=int(train.sum()),n_test=int(test.sum()),
                            train_mae=float(np.mean(abs(r[train]))),
                            test_mae=float(np.mean(abs(r[test]))) if test.any() else None,
                            test_signed_mean=float(np.mean(r[test])) if test.any() else None)
        result[tag]=rows
    return result


def ccd11b_self_test():
    yy,xx=np.indices((61,61),dtype=float);x=xx-30.2;y=yy-29.7
    r=np.hypot(x,y);keep=(r<15)|((r>=19)&(r<26))
    x=x[keep];y=y[keep];core=r[keep]<15
    for kind,width,beta in (("gaussian",2.3,None),("moffat",3.1,2.7)):
        v=2.1*ccd11_psf_shape(x,y,.4,-.3,width,beta)+.004
        f=ccd11_star_fit(x,y,v,np.full_like(v,1e6),core,kind)
        assert f["status"]=="DIAGNOSTIC_NOT_ADOPTED"
        np.testing.assert_allclose(f["width_pix"],width,rtol=1e-6)
        np.testing.assert_allclose(f["centroid_shift_pix"],[.4,-.3],atol=1e-6)
        if beta is not None:
            np.testing.assert_allclose(f["beta"],beta,rtol=1e-6)
        fixed=ccd11_star_fit(x,y,v,np.full_like(v,1e6),core,kind,(width,beta))
        assert fixed["status"]=="DIAGNOSTIC_NOT_ADOPTED"
        np.testing.assert_allclose(fixed["core_signed_residual_counts_per_s"],0.,atol=1e-7)
    blocks=[dict(east=x,north=y,quadrant=int(x>=0)+2*int(y>=0),mean=.001+.0002*x/100.-.0003*y/100.)
            for x in (-150.,-100.,100.,150.) for y in (-150.,-100.,100.,150.)]
    sky=ccd11_sky_models(blocks)
    for v in sky.values():
        np.testing.assert_allclose(v["plane"]["coefficients_counts_per_s_pix"],[.001,.0002,-.0003],atol=1e-10)
    return True


def ccd11_select_row(rows,items,exp):
    """Resolve one catalogue row by exact exposure/detector/HDU identity."""
    if set(items)!={"ooi","oow","ood"}:
        raise ValueError("Incomplete CCD triplet")
    identities={(str(v["expnum"]),str(v["ccdname"]).strip().upper(),int(v["image_hdu"]))
                for v in items.values()}
    if len(identities)!=1:
        raise ValueError("CCD triplet identities disagree: "+str(sorted(identities)))
    identity=next(iter(identities))
    if identity[0]!=str(exp):
        raise ValueError("Unexpected exposure identity: "+str(identity))
    matches=[r for r in rows if str(r["expnum"])==identity[0] and r["filter"]=="z"
             and str(r["ccdname"]).strip().upper()==identity[1] and int(r["image_hdu"])==identity[2]]
    if len(matches)!=1:
        raise ValueError("Expected exactly one CCD lineage row for "+str(identity)+"; found "+str(len(matches)))
    row=matches[0]
    if int(row["height"])<=0 or int(row["width"])<=0:
        raise ValueError("Invalid CCD lineage dimensions")
    return row


def ccd11_identity_self_test():
    first=dict(expnum=77275,filter="z",ccdname="CCD1",image_hdu=1,height=2000,width=4000)
    wanted=dict(first,ccdname="CCD3",image_hdu=3,height=4000,width=4000)
    items={role:dict(expnum="77275",ccdname="CCD3",image_hdu=3) for role in ("ooi","oow","ood")}
    for rows in ([first,wanted],[wanted,first]):
        assert ccd11_select_row(rows,items,"77275") is wanted
    for rows,bad in (([first],items),([wanted,wanted],items),([wanted],dict(items,ood=dict(items["ood"],image_hdu=2))),([dict(wanted,filter="r")],items)):
        try:
            ccd11_select_row(rows,bad,"77275")
        except ValueError:
            continue
        raise AssertionError("Ambiguous/mismatched identity accepted")
    return True


CCD11B_SHA="146f05e3c07db0a2abd0a9ea958f6d3924df898f1b0bc1896a14d942ca8bcd7b"


def ccd11c_signed_amplitude(y,t,sigma):
    """Signed one-parameter robust fit; no clipping or positive flux prior."""
    y=np.asarray(y,float);t=np.asarray(t,float);sigma=np.asarray(sigma,float)
    if len(y)<8 or not np.isfinite(y).all() or not np.isfinite(t).all() or not np.isfinite(sigma).all() or np.any(sigma<=0) or not np.any(t):
        return dict(status="BLOCKED_SUPPORT")
    start=float(np.sum(t*y/sigma**2)/np.sum(t*t/sigma**2))
    f=least_squares(lambda v:(y-v[0]*t)/sigma,[start],loss="soft_l1",f_scale=2.,
                    x_scale="jac",ftol=1e-10,xtol=1e-10,gtol=1e-10)
    r=y-f.x[0]*t
    return dict(status="DIAGNOSTIC_NOT_ADOPTED" if f.success else "BLOCKED_FIT",
                amplitude_nMgy=float(f.x[0]),objective=float(2*f.cost),n_groups=len(y),
                mean_abs_standardized=float(np.mean(abs(r/sigma))))


def ccd11c_self_test():
    t=np.linspace(.00001,.001,80);sig=np.full_like(t,.0001)
    for amplitude in (-40.,180.):
        f=ccd11c_signed_amplitude(amplitude*t,t,sig)
        assert f["status"]=="DIAGNOSTIC_NOT_ADOPTED"
        np.testing.assert_allclose(f["amplitude_nMgy"],amplitude,rtol=1e-10)
    return True


def ccd11c_ring_summary(data,model,keep,rad,east,north,area):
    out=[]
    for lo,hi in zip(TOTAL_EDGES[:-1],TOTAL_EDGES[1:]):
        geom=(rad>=lo)&(rad<hi)
        for q in ("all","0","1","2","3"):
            m=geom&keep
            if q!="all":
                m&=(east>=0 if int(q)%2 else east<0)&(north>=0 if int(q)>=2 else north<0)
            n=int(m.sum())
            row=dict(lo_arcsec=float(lo),hi_arcsec=float(hi),quadrant=q,n_pixels=n)
            if n:
                a=data[m];b=model[m]
                row.update(mean_observed_SB=float(a.mean()/area),mean_model_SB=float(b.mean()/area),
                           mean_residual_SB=float((a-b).mean()/area),
                           signed_observed_nMgy=float(a.sum()),signed_model_nMgy=float(b.sum()),
                           signed_residual_nMgy=float((a-b).sum()))
            out.append(row)
    return out


def ccd11c_compare(root,a,cal,prior,row,w,window,area,east,north,r,rad,safe,im,wt,scene,node):
    from benchmark_bk5n_ccd_matched import sky_geometry,tile_summary,pair_geometry,stats
    assert ccd11c_self_test()
    if sha(a.asymptotic_report)!=TOTAL10F_SHA or sha(a.moffat_report)!=MOFFAT_SHA:
        raise ValueError("Frozen structural/PSF receipt differs")
    tot=read(a.asymptotic_report,"joint-scene.json")
    if tot["science_adopted"] or tot["git_dirty"] or not tot["originals_unchanged"] or not tot["total10f_self_test_pass"]:
        raise ValueError("Invalid structural parent")
    t=tot["total10f_fits"]["elliptical_dev:outer_profile:constant"]
    np.testing.assert_array_equal(node,t["geometry_node"])
    p=np.asarray(t["supports"]["outer_complement"]["isophote_then_model"]["fits"]["corrected_white:75:single"]["parameters_total_re_n"])
    # Unit-flux radial shapes only, no colour prior or use of gr fluxes.
    shapes={"g_shape":p[0,1:],"r_shape":p[1,1:]}
    common=cal["common_free_fit_ids"];records=cal["stellar_fits"]
    near=sorted(common,key=lambda i:records[i]["offset_arcsec"])[:8]
    alpha=float(np.median([records[i]["fits"]["moffat"]["width_pix"] for i in near]))
    beta=float(np.median([records[i]["fits"]["moffat"]["beta"] for i in near]))
    y,x=np.mgrid[-15:16,-15:16]
    ck=ccd11_psf_shape(x,y,0.,0.,alpha,beta,order=8);ck/=ck.sum()
    ps=read(a.moffat_report,"psf0-report.json")
    with zipfile.ZipFile(a.moffat_report) as z:
        raw=z.read("z-kernel.npy")
    if ps["bands"]["z"]["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(raw).hexdigest()!=ps["bands"]["z"]["kernel_sha256"]:
        raise ValueError("Frozen coadd z core differs")
    zk=np.load(io.BytesIO(raw),allow_pickle=False)
    np.testing.assert_allclose(zk.sum(),1.,rtol=1e-10,atol=1e-10)
    frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band="z")
    cw=frame.wcs;cwin,ccenter,ca,ce,cn,cr=sky_geometry(cw,frame.shape)
    ax,ay,bx,by=cwin;csl=np.s_[ay:by,ax:bx]
    ci=frame.image_nMgy[csl];cv=frame.valid[csl];ciw=frame.invvar_nMgy2[csl]
    cer,_=ellipse(ce,cn,node)
    x0,y0,x1,y1=window
    factor=10**((22.5-float(row["ccdzpt"]))/2.5)
    np.testing.assert_allclose(float(row["ccdzpt"]),cal["conditional_catalogue_zero_point"],atol=1e-12)
    fullcat=scene["bands"]["z"]["near_or_large_sources"]
    def veto(cat,ww,win,shape,pa,guard):
        ra=np.array([v["ra_deg"] for v in cat]);dec=np.array([v["dec_deg"] for v in cat])
        size=np.array([max(0.,float(v["shape_r_arcsec"] or 0.)) for v in cat])
        xx,yy=ww.all_world2pix(ra,dec,0)
        if not np.isfinite([xx,yy]).all():raise ValueError("Nonfinite catalogue projection")
        return circle_union(shape,np.column_stack((xx-win[0],yy-win[1])),np.maximum(guard,3*size)/np.sqrt(pa))
    cat=[v for v in fullcat if not(v["source_brick"]=="1508p682" and int(v["objid"])==3540)]
    # Retain exactly the previous T05f exception, not an adopted membership.
    grids={"ccd":(im.astype(float)*factor,wt.astype(float)/factor**2,safe,east,north,r,rad,area,ck,w,window),
           "coadd":(ci,ciw,cv,ce,cn,cr,cer,ca,zk,cw,cwin)}
    profiles={};corrected={};models={};masks={}
    for name,(data,ivar,valid,e,n,rr,er,pa,kernel,ww,win) in grids.items():
        template={}
        nodes=np.arange(0,np.ceil(er.max()*4)/4+.251,.25)
        for label,(re,ind) in shapes.items():
            val=sersic_intensity(nodes,1./total(1.,re,ind,node[2],pa),re,ind)
            template[label]=fftconvolve(np.interp(er,nodes,val),kernel,mode="same")
        profiles[name]={};corrected[name]={};models[name]={};masks[name]={}
        for guard in (4.5,9.):
            target_veto=veto(cat,ww,win,data.shape,pa,guard)
            sky_veto=veto(fullcat,ww,win,data.shape,pa,guard)
            keep=valid&~target_veto&(er<75.)
            if np.any(keep[0]) or np.any(keep[-1]) or np.any(keep[:,0]) or np.any(keep[:,-1]):
                raise ValueError("Target touches crop edge")
            yy,xx=np.indices(data.shape)
            keys=np.column_stack(((yy[keep]+win[1])//16,(xx[keep]+win[0])//16))
            _,inv=np.unique(keys,axis=0,return_inverse=True)
            groups=np.full(data.shape,-1,int);groups[keep]=inv;counts=np.bincount(inv)
            formal=np.bincount(inv,weights=1./ivar[keep],minlength=len(counts))/counts**2
            for inner in (120.,150.):
                key=str(guard)+":"+str(inner)
                sk=valid&~sky_veto&(rr>=inner)&(rr<=210.)
                if name=="ccd":
                    rawsky=tile_summary(im,sk,e,n,(win[0],win[1]))
                    old=cal["sky"][key]
                    np.testing.assert_equal(clean(rawsky["blocks"]),old["blocks"])
                    if int(sk.sum())!=old["safe_pixels"]:raise ValueError("CCD sky replay differs")
                    sky=old["fits"]
                else:
                    rawsky=tile_summary(data,sk,e,n,(win[0],win[1]))
                    if rawsky["status"]!="CONDITIONAL_SKY":
                        profiles[name][key]=dict(status="BLOCKED_SKY_SUPPORT");continue
                    sky=ccd11_sky_models(rawsky["blocks"])
                block=np.array([v["mean"] for v in rawsky["blocks"]])
                unit=factor if name=="ccd" else 1.
                record=dict(status="DIAGNOSTIC_NOT_ADOPTED",n_pixels=int(keep.sum()),n_groups=len(counts),sky_blocks=rawsky["blocks"],sky_fits=sky,fits={})
                profiles[name][key]=record
                for fam in ("constant","plane"):
                    co=sky["full"][fam]
                    if co["status"]!="DIAGNOSTIC_NOT_ADOPTED":continue
                    c=np.asarray(co["coefficients_counts_per_s_pix"])*unit
                    bg=c[0] if fam=="constant" else c[0]+c[1]*e/100.+c[2]*n/100.
                    data0=data-bg
                    noise=max(float(co["training_scale_counts_per_s_pix"])*unit,1e-12)
                    sigma=np.sqrt(formal+noise**2)
                    y=group_mean(data0,groups,counts)
                    tag=key+":"+fam;corrected[name][tag]=data0;masks[name][tag]=keep
                    for label,unit_model in template.items():
                        fit=ccd11c_signed_amplitude(y,group_mean(unit_model,groups,counts),sigma)
                        record["fits"][fam+":"+label]=fit
                        if fit["status"]!="DIAGNOSTIC_NOT_ADOPTED":continue
                        model=fit["amplitude_nMgy"]*unit_model
                        fit["rings"]=ccd11c_ring_summary(data0,model,keep,er,e,n,pa)
                        models[name][tag+":"+label]=model
                print("CCD-11c",name,key,flush=True)
    # Native reciprocal centers: common masks and membership in both
    # ellipses, no interpolated intensities or equal-footprint claim.
    yy,xx,iy,ix,dist=pair_geometry(w,cw,window,cwin,r,cr)
    paired={}
    for tag in sorted(set(corrected["ccd"])&set(corrected["coadd"])):
        good=masks["ccd"][tag][iy,ix]&masks["coadd"][tag][yy,xx]
        a0=corrected["ccd"][tag][iy,ix]/area;b0=corrected["coadd"][tag][yy,xx]/ca
        rec=dict(n_pairs=int(good.sum()),rings=[],model_residual_comparisons={})
        for lo,hi in zip(TOTAL_EDGES[:-1],TOTAL_EDGES[1:]):
            m=good&(rad[iy,ix]>=lo)&(rad[iy,ix]<hi)&(cer[yy,xx]>=lo)&(cer[yy,xx]<hi)
            for q in ("all","0","1","2","3"):
                sel=m.copy()
                if q!="all":
                    sel&=(ce[yy,xx]>=0 if int(q)%2 else ce[yy,xx]<0)&(cn[yy,xx]>=0 if int(q)>=2 else cn[yy,xx]<0)
                rec["rings"].append(dict(lo_arcsec=float(lo),hi_arcsec=float(hi),quadrant=q,
                     ccd_SB=stats(a0[sel]),coadd_SB=stats(b0[sel]),difference_SB=stats(a0[sel]-b0[sel])))
        # Fixed, previously flagged anomaly location, not selected on
        # these fits. Compare excess after own native PSF model.
        spot=good&(np.hypot(ce[yy,xx]-24.65886274243196,cn[yy,xx]-8.537716368073234)<5.)
        for label in shapes:
            k=tag+":"+label
            if k not in models["ccd"] or k not in models["coadd"]:continue
            u=a0-models["ccd"][k][iy,ix]/area
            v=b0-models["coadd"][k][yy,xx]/ca
            rec["model_residual_comparisons"][label]=dict(ccd_peak_residual_SB=stats(u[spot]),
                coadd_peak_residual_SB=stats(v[spot]),paired_peak_difference_SB=stats((u-v)[spot]),
                all_residual_difference_SB=stats((u-v)[good]))
        paired[tag]=rec
    return dict(status="DIAGNOSTIC_NOT_ADOPTED",self_test_pass=True,shape_parameters_re_n=shapes,
                conditional_factor_nMgy_per_counts_s=factor,ccd_psf=dict(nearest_ids=near,alpha_pix=alpha,beta=beta,
                finite_kernel_shape=ck.shape,continuous_fwhm_arcsec=2*alpha*np.sqrt(2**(1/beta)-1)*np.sqrt(area)),
                coadd_psf_kernel_shape=zk.shape,native=profiles,paired=paired,
                pair_separation_arcsec=stats(dist),
                policy="Fixed gr geometry, two fixed gr radial shapes, signed z amplitudes independently fit on native 16px groups with formal variance plus external block MAD floor; constant/plane backgrounds from independent angular sky support, no restored pixels. Coadd z frozen finite core, CCD nearest-eight median Moffat finite 31px normalized core integrated 8x8. Same angular catalogue veto except earlier target objid3540 exclusion for target only. Reciprocal native center comparisons with both ring memberships; not equal pixel footprints, PSF matching, independent photons or calibration. Fixed 5 arcsec anomaly spot from prior CCD audit. No free z morphology, total flux adoption or calibrated error.")


def ccd11b_main():
    from benchmark_bk5n_ccd_download import digest,frozen,LINEAGE_SHA
    from benchmark_bk5n_ccd_matched import CCD_SHA,SCENE_SHA,sky_geometry,compare_wcs,tile_summary
    from benchmark_bk5n_ccd_multiexposure import read_product
    from benchmark_bk5n_ccd_star_scale import BRICKS,cohort
    from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
    from astropy.wcs import WCS
    p=argparse.ArgumentParser(description="CCD-11b strict 77275 stellar core and sky transfer")
    p.add_argument("--ccd11-calibration-diagnostic",action="store_true",required=True)
    for name in ("directory","preflight-report","download-report","lineage-report","ccd-report","scene-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--calibration-report",type=Path,help="CCD-11c frozen 11b")
    p.add_argument("--asymptotic-report",type=Path)
    p.add_argument("--moffat-report",type=Path)
    a=p.parse_args()
    if a.calibration_report is not None and (a.asymptotic_report is None or a.moffat_report is None):
        p.error("CCD-11c requires --asymptotic-report and --moffat-report")
    root=a.directory.resolve(strict=True);repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):
        raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    for path,blob in (("scripts/benchmark_bk5n_ccd_multiexposure.py","eaff36b2ef446d03453b4496c24f03ee5371976f"),
                      ("scripts/benchmark_bk5n_ccd_star_scale.py","b639615f3fad8efbeb90f1da6e48af917e039bde")):
        if git("rev-parse","HEAD:"+path)!=blob:
            raise ValueError("Frozen helper differs")
    prior=frozen(a.preflight_report,CCD11A_SHA)
    if (prior["git_commit"]!="04065413e651052f149a0bb65b8478f066d6e773" or prior["git_dirty"]
            or not prior["originals_unchanged"] or prior["science_adopted"] or prior["quarantine_used"]
            or prior["strict_exposures"]!=["77275"] or not prior["synthetic_joint_operator"]["pass_"]
            or prior["parent_sha256"]["lineage"]!=LINEAGE_SHA or prior["parent_sha256"]["ccd"]!=CCD_SHA):
        raise ValueError("Unexpected CCD-11a status")
    dl=frozen(a.download_report,DOWNLOAD_SHA)
    lineage=frozen(a.lineage_report,LINEAGE_SHA);ccd=frozen(a.ccd_report,CCD_SHA)
    if digest(a.scene_report)!=SCENE_SHA or not dl["complete"]:
        raise ValueError("Frozen catalogue parents differ")
    scene=read(a.scene_report,"scene-sky-report.json")
    inputs={v["relative_path"]:v["sha256"] for v in dl["results"]}
    if len(inputs)!=22:
        raise ValueError("Original coadd census differs")
    strict=prior["checked_strict_original_sha256"]
    if len(strict)!=3:
        raise ValueError("Strict triplet census differs")
    inputs.update(strict)
    def verify():
        for rel,h in inputs.items():
            src=root/rel
            if src.is_symlink() or not src.is_file() or digest(src)!=h:
                raise ValueError("Original differs "+rel)
    verify()
    assert ccd11b_self_test()
    assert ccd11_identity_self_test()
    selected=[v for v in ccd["results"] if str(v["expnum"])=="77275"]
    items={v["role"]:v for v in selected}
    if len(selected)!=3 or set(items)!={"ooi","oow","ood"} or any(v["status"]!="ARCHIVE_BYTES_VERIFIED" or strict.get(v["relative_path"])!=v["sha256"] for v in items.values()):
        raise ValueError("Strict triplet differs")
    row=ccd11_select_row(lineage["samples"]["dr11/1508p682"]["rows"],items,"77275")
    identity=dict(expnum=str(row["expnum"]),filter=row["filter"],ccdname=row["ccdname"],
                  image_hdu=int(row["image_hdu"]),height=int(row["height"]),width=int(row["width"]))
    print("CCD-11b exact lineage identity:",identity,flush=True)
    arrays={};headers={}
    for role,item in items.items():
        try:
            arrays[role],headers[role],_=read_product(root/item["relative_path"],row,item)
        except ValueError as exc:
            raise ValueError("Strict CCD read failed for "+role+" "+str(identity)+": "+str(exc)) from exc
    im,wt,dq=(arrays[k] for k in ("ooi","oow","ood"));w=WCS(headers["ooi"]).celestial
    for role in ("oow","ood"):
        if compare_wcs(w,headers[role],im.shape)["status"]!="MATCH":
            raise ValueError("Auxiliary WCS differs")
    valid=np.isfinite(im)&np.isfinite(wt)&(wt>0)&(dq==0)
    window,center,area,east,north,r=sky_geometry(w,im.shape)
    x0,y0,x1,y1=window;sl=np.s_[y0:y1,x0:x1];ny,nx=im.shape
    scale=np.sqrt(area)
    np.testing.assert_allclose(area,prior["exposures"]["77275"]["pixel_area_arcsec2"],rtol=1e-10)
    node=np.asarray(prior["exposures"]["77275"]["target_geometry_node"])
    rad,_=ellipse(east,north,node);yy,xx=np.mgrid[y0:y1,x0:x1]
    edge=np.minimum(np.minimum(xx,nx-1-xx),np.minimum(yy,ny-1-yy))
    safe=valid[sl]&(edge>=128)
    old=prior["exposures"]["77275"]["guard_census"]["128"]
    assert int(((rad<75.)&safe).sum())==old["target_strict_pixels"]
    assert int((safe&(r>=120.)&(r<=210.)).sum())==old["sky_strict_pixels_before_catalogue_veto"]
    if a.calibration_report is not None:
        cal=frozen(a.calibration_report,CCD11B_SHA)
        if (cal["git_commit"]!="8114716efcfec5bcb0195a7f9fd302885e696d92" or cal["git_dirty"]
                or not cal["originals_unchanged"] or cal["science_adopted"] or cal["quarantine_used"]
                or cal["calibration_adopted"] or cal["psf_adopted"] or cal["covariance_calibrated"]
                or not cal["identity_self_test_pass"] or not cal["synthetic_self_test_pass"]
                or cal["detector_identity"]!=identity or len(cal["common_free_fit_ids"])!=22
                or cal["parent_sha256"]!=dict(preflight=CCD11A_SHA,download=DOWNLOAD_SHA,lineage=LINEAGE_SHA,ccd=CCD_SHA,scene=SCENE_SHA)):
            raise ValueError("Unexpected CCD-11b receipt")
        evidence=ccd11c_compare(root,a,cal,prior,row,w,window,area,east,north,r,rad,safe,im[sl],wt[sl],scene,node)
        verify()
        if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:
            raise RuntimeError("Checkout changed")
        out=dict(status="DIAGNOSTIC_NOT_ADOPTED",git_commit=commit,git_dirty=False,science_adopted=False,
                 calibration_adopted=False,psf_adopted=False,covariance_calibrated=False,quarantine_used=False,
                 originals_unchanged=True,detector_identity=identity,
                 parent_sha256=dict(cal["parent_sha256"],calibration=CCD11B_SHA,asymptotic=TOTAL10F_SHA,moffat=MOFFAT_SHA),
                 comparison=evidence)
        stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        dest=root/f"ccd-11c-z-native-comparison-{stamp}.json"
        with dest.open("x",encoding="utf-8") as handle:
            json.dump(clean(out),handle,indent=2,allow_nan=False)
        print("Report:",dest,flush=True)
        return 0
    catalog=[]
    for brick in BRICKS:
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band="z")
        cat=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=brick,frame=frame,include_nonprimary=True)
        catalog.extend(dict(v,source_brick=brick) for v in cat.rows)
        del frame,cat
    stars=cohort(catalog)
    stamps={};records={}
    for star in stars:
        sid=str(star["ref_id"])
        x,y=map(float,w.all_world2pix(star["ra_deg"],star["dec_deg"],0))
        rec=dict(center_xy=[x,y],offset_arcsec=star["offset_arcsec"],fits={})
        records[sid]=rec
        if not np.isfinite([x,y]).all() or min(x,y,nx-1-x,ny-1-y)<168:
            rec["status"]="BLOCKED_EDGE";continue
        ix=int(np.floor(x));iy=int(np.floor(y));pad=40
        ss=np.s_[iy-pad:iy+pad+1,ix-pad:ix+pad+1]
        Y,X=np.mgrid[iy-pad:iy+pad+1,ix-pad:ix+pad+1]
        rr=np.hypot(X-x,Y-y)*scale
        m=(rr<4.)|((rr>=5.)&(rr<7.))
        if not valid[ss][m].all() or np.sum(rr<4.)<32 or np.sum((rr>=5.)&(rr<7.))<32:
            rec["status"]="BLOCKED_MASK_OR_SUPPORT";continue
        stamps[sid]=((X-x)[m],(Y-y)[m],im[ss][m].astype(float),wt[ss][m].astype(float),rr[m]<4.)
        rec["status"]="DIAGNOSTIC_NOT_ADOPTED"
        for kind in ("gaussian","moffat"):
            rec["fits"][kind]=ccd11_star_fit(*stamps[sid],kind)
    # Common cohort avoids comparing different stars across PSF families.
    common=[sid for sid in stamps if all(records[sid]["fits"][k]["status"]=="DIAGNOSTIC_NOT_ADOPTED" for k in ("gaussian","moffat"))]
    for sid in common:
        xy=np.asarray(records[sid]["center_xy"])
        neighbors=sorted((q for q in common if q!=sid),key=lambda q:float(np.linalg.norm(np.asarray(records[q]["center_xy"])-xy)))[:8]
        rec=records[sid];rec["heldout_training_ids"]=neighbors;rec["heldout"]={}
        if len(neighbors)<5:
            rec["heldout_status"]="BLOCKED_SMALL_COHORT";continue
        rec["heldout_status"]="CONDITIONAL_SHAPE_TRANSFER"
        for kind in ("gaussian","moffat"):
            width=float(np.median([records[q]["fits"][kind]["width_pix"] for q in neighbors]))
            beta=float(np.median([records[q]["fits"][kind]["beta"] for q in neighbors])) if kind=="moffat" else None
            rec["heldout"][kind]=ccd11_star_fit(*stamps[sid],kind,(width,beta))
    # Catalogue mask is frozen independently of the stellar residuals.
    # Same conservative angular veto convention as previous CCD audit.
    cat=scene["bands"]["z"]["near_or_large_sources"]
    ra=np.array([v["ra_deg"] for v in cat]);dec=np.array([v["dec_deg"] for v in cat])
    sizes=np.array([max(0.,float(v["shape_r_arcsec"] or 0.)) for v in cat])
    cx,cy=w.all_world2pix(ra,dec,0);pos=np.column_stack((cx-x0,cy-y0))
    skies={}
    for guard in (4.5,9.):
        veto=circle_union(r.shape,pos,np.maximum(guard,3*sizes)/scale)
        for inner in (120.,150.):
            keep=safe&~veto&(r>=inner)&(r<=210.)
            b=tile_summary(im[sl],keep,east,north,(x0,y0))
            skies[str(guard)+":"+str(inner)]=dict(safe_pixels=int(keep.sum()),**b,
                fits=ccd11_sky_models(b["blocks"]) if b["status"]=="CONDITIONAL_SKY" else {})
    verify()
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:
        raise RuntimeError("Checkout changed")
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",git_commit=commit,git_dirty=False,science_adopted=False,
             calibration_adopted=False,psf_adopted=False,covariance_calibrated=False,quarantine_used=False,
             originals_unchanged=True,synthetic_self_test_pass=True,identity_self_test_pass=True,
             exposure="77275",filter="z",detector_identity=identity,
             parent_sha256=dict(preflight=CCD11A_SHA,download=DOWNLOAD_SHA,lineage=LINEAGE_SHA,ccd=CCD_SHA,scene=SCENE_SHA),
             pixel_area_arcsec2=area,conditional_catalogue_zero_point=float(row["ccdzpt"]),
             n_catalogue_stars=len(stars),common_free_fit_ids=common,stellar_fits=records,sky=skies,
             policy="Strict verified 77275 only, no quarantine or network. Prior isolated Gaia cohort; native circular Gaussian and Moffat continuous cores integrated by 4x4 midpoint quadrature with 8x8 replay, signed core and sky samples, free centroid amplitude constant sky; common cohort leave-one-star-out local median shape from up to eight other stars, refit heldout centroid/amplitude/sky, conditional shape transfer. No infinite-wing calibration or PSF adoption. External 64px blocks at 120/150-210 arcsec with frozen catalogue veto 4.5/9 arcsec minimum, constant/affine robust block-mean fits and quadrant omissions, no sky adoption, no uncertainty calibration or galaxy flux. No real multiexposure inference.")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"ccd-11b-native-calibration-diagnostic-{stamp}.json"
    with dest.open("x",encoding="utf-8") as f:
        json.dump(clean(out),f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","scene-report","aperture-report","moffat-report","geometry-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--target-report",type=Path,required=True)
    p.add_argument("--injection-report",type=Path,required=True)
    p.add_argument("--central-report",type=Path,required=True)
    p.add_argument("--psf-stress-parent",type=Path,help="CORE-03d frozen P7a joint scene")
    p.add_argument("--finite-bridge-report",type=Path,help="CORE-03c frozen scale and provenance")
    p.add_argument("--scene-morphology-report",type=Path,help="SCENE-06e frozen morphology experiment")
    p.add_argument("--scene-baseline-report",type=Path,help="SCENE-06e frozen P7a joint scene")
    p.add_argument("--target-scene-report",type=Path,help="SKY-07a frozen SCENE-06e")
    p.add_argument("--joint-sky-report",type=Path,help="GEOM-08a frozen SKY-07a")
    p.add_argument("--sky-recovery-report",type=Path,help="GEOM-08a frozen SKY-07b")
    p.add_argument("--free-geometry-report",type=Path,help="GEOM-08c frozen GEOM-08a")
    p.add_argument("--geometry-recovery-report",type=Path,help="GEOM-08c frozen GEOM-08b")
    p.add_argument("--joint-geometry-report",type=Path,help="STRUCT-09a frozen GEOM-08c")
    p.add_argument("--radial-model-report",type=Path,help="STRUCT-09b frozen STRUCT-09a")
    p.add_argument("--isophote-report",type=Path,help="STRUCT-09c frozen STRUCT-09b")
    p.add_argument("--flexible-profile-report",type=Path,help="TOTAL-10a frozen STRUCT-09c")
    p.add_argument("--native-aperture-report",type=Path,help="TOTAL-10b frozen TOTAL-10a")
    p.add_argument("--aperture-covariance-report",type=Path,help="TOTAL-10c frozen TOTAL-10b")
    p.add_argument("--mask-restoration-report",type=Path,help="TOTAL-10d frozen TOTAL-10c")
    p.add_argument("--mask-recovery-report",type=Path,help="TOTAL-10e frozen TOTAL-10d")
    p.add_argument("--restored-covariance-report",type=Path,help="TOTAL-10f frozen TOTAL-10e")
    a=p.parse_args()
    asymptotic_run=a.restored_covariance_report is not None
    restored_covariance_run=a.mask_recovery_report is not None
    if asymptotic_run and not restored_covariance_run:
        raise ValueError("TOTAL-10f requires TOTAL-10e parents")
    mask_recovery_run=a.mask_restoration_report is not None
    if restored_covariance_run and not mask_recovery_run:
        raise ValueError("TOTAL-10e requires TOTAL-10d parents")
    restoration_run=a.aperture_covariance_report is not None
    if mask_recovery_run and not restoration_run:
        raise ValueError("TOTAL-10d requires TOTAL-10c parents")
    covariance_run=a.native_aperture_report is not None
    if restoration_run and not covariance_run:
        raise ValueError("TOTAL-10c requires TOTAL-10a/b parents")
    total_run=a.flexible_profile_report is not None
    if covariance_run and not total_run:
        raise ValueError("TOTAL-10b requires TOTAL-10a parents")
    flexible_run=a.isophote_report is not None
    if total_run and not flexible_run:
        raise ValueError("TOTAL-10a requires STRUCT-09c parents")
    isophote_run=a.radial_model_report is not None
    if flexible_run and not isophote_run:
        raise ValueError("STRUCT-09c requires STRUCT-09b parents")
    structure_run=a.joint_geometry_report is not None
    if isophote_run and not structure_run:
        raise ValueError("STRUCT-09b requires STRUCT-09a parents")
    joint_geom=a.free_geometry_report is not None
    if structure_run and not joint_geom:
        raise ValueError("STRUCT-09a requires GEOM-08c parents")
    geom_run=a.joint_sky_report is not None
    if joint_geom!=(a.geometry_recovery_report is not None) or (joint_geom and not geom_run):
        raise ValueError("GEOM-08c requires GEOM-08a/b and SKY-07a/b parents")
    if geom_run!=(a.sky_recovery_report is not None):
        raise ValueError("Both GEOM-08a reports required together")
    sky_run=a.target_scene_report is not None
    if geom_run and not sky_run:
        raise ValueError("GEOM-08a requires SKY-07a parents")
    morphology_run=a.scene_morphology_report is not None
    if sky_run and not morphology_run:
        raise ValueError("SKY-07a requires SCENE-06e parents")
    if morphology_run!=(a.scene_baseline_report is not None):
        raise ValueError("Both SCENE-06e reports required together")
    if morphology_run and (a.psf_stress_parent is not None or a.finite_bridge_report is not None):
        raise ValueError("SCENE-06e and CORE-03d are separate modes")
    root=a.directory.resolve(strict=True)
    stress=a.psf_stress_parent is not None
    if stress != (a.finite_bridge_report is not None):
        raise ValueError("Both CORE-03d reports required together")
    paths={k:getattr(a,k+"_report") for k in ("download","scene","aperture","moffat","geometry")}
    hashes={k:sha(v) for k,v in paths.items()}
    if hashes!={"download":DOWNLOAD_SHA,"scene":SCENE_SHA,"aperture":AP_SHA,"moffat":MOFFAT_SHA,"geometry":GEO_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    if sha(a.target_report)!=P4_SHA or sha(a.injection_report)!=P5_SHA:
        raise ValueError("Frozen P4/P5 receipts differ")
    p4=read(a.target_report,"spatial-target.json")
    p5=read(a.injection_report,"spatial-injection.json")
    if (p4["parent_sha256"]!=hashes or p5["parent_sha256"]!=dict(hashes,target=P4_SHA)
        or p4["science_adopted"] or p5["science_adopted"]
        or p4["git_dirty"] or p5["git_dirty"]
        or not p4["originals_unchanged"] or not p5["originals_unchanged"]
        or p4["frozen_estimator_blob"]!=FROZEN_BLOB or p5["frozen_estimator_blob"]!=FROZEN_BLOB):
        raise ValueError("P4/P5 lineage mismatch")
    if sha(a.central_report)!=P6_SHA:raise ValueError("Frozen P6 hash differs")
    p6=read(a.central_report,"central-source.json")
    if (p6["parent_sha256"]!=dict(hashes,target=P4_SHA,injection=P5_SHA)
        or p6["git_commit"]!="cfe9397a6c7f4af856f5ada5441c539328f60ac6"
        or p6["git_dirty"] or p6["science_adopted"] or not p6["originals_unchanged"]):
        raise ValueError("P6 lineage differs")
    ap=read(a.aperture_report,"aperture-report.json")
    sc=read(a.scene_report,"scene-sky-report.json")
    ps=read(a.moffat_report,"psf0-report.json")
    geo=read(a.geometry_report,"geometry-report.json")
    for parent in (ap,sc,ps,geo):
        if (tuple(parent["target"])!=TARGET or parent["science_adopted"] or parent["git_dirty"]
            or not parent["originals_unchanged"] or (parent["release"],parent["region"])!=(RELEASE,REGION)):
            raise ValueError("Unexpected parent identity")
    if (geo["git_commit"]!=GEO_COMMIT or geo["parent_sha256"]!={k:v for k,v in hashes.items() if k!="geometry"}
        or not geo["p21_replay_pass"] or geo["geometry_adopted"] or ap["git_commit"]!=AP_COMMIT
        or ap["brick"]!=BRICK or ps["brick"]!=BRICK or geo["brick"]!=BRICK):
        raise ValueError("Unexpected parent lineage")
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"): raise ValueError("Require clean checkout")
    if git("rev-parse","HEAD:scripts/benchmark_kdg61_spatial_injection.py")!=FROZEN_BLOB:
        raise ValueError("Frozen estimator changed")
    self_test()
    group_self_test()
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22: raise ValueError("Unexpected original census")
    for rel,e in entries.items():
        if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]: raise ValueError("Input differs: "+rel)
    if stress:
        if sha(a.psf_stress_parent)!=STRESS_PARENT_SHA or sha(a.finite_bridge_report)!=BRIDGE_SHA:
            raise ValueError("Frozen CORE-03d parents differ")
        previous=read(a.psf_stress_parent,"joint-scene.json")
        bridge=read(a.finite_bridge_report,"psf-wings.json")
        if (previous["git_commit"]!="ce554a5f7f85f46b6fbc83c4d9fb70a87a9da261" or
                previous["parent_sha256"]!=dict(hashes,target=P4_SHA,injection=P5_SHA,central=P6_SHA) or
                not previous["synthetic_self_test_pass"] or bridge["git_commit"]!=BRIDGE_COMMIT or
                bridge["parent_sha256"]["download"]!=hashes["download"] or
                bridge["parent_sha256"]["moffat"]!=hashes["moffat"] or
                any(q["git_dirty"] or q["science_adopted"] or not q["originals_unchanged"] or
                    tuple(q["target"])!=TARGET or q["brick"]!=BRICK or
                    (q["release"],q["region"])!=(RELEASE,REGION) for q in (previous,bridge)) or
                any(bridge[k] is not False for k in ("wings_validated","spatial_transfer_validated","noise_covariance_calibrated"))):
            raise ValueError("Unexpected frozen stress lineage")
    if morphology_run:
        if sha(a.scene_baseline_report)!=STRESS_PARENT_SHA or sha(a.scene_morphology_report)!=SCENE_MORPHOLOGY_SHA:
            raise ValueError("Frozen SCENE-06e parents differ")
        scene_previous=read(a.scene_baseline_report,"joint-scene.json")
        morphology_receipt=read(a.scene_morphology_report,"robust-scale.json")
        if (scene_previous["git_commit"]!="ce554a5f7f85f46b6fbc83c4d9fb70a87a9da261" or
                scene_previous["parent_sha256"]!=dict(hashes,target=P4_SHA,injection=P5_SHA,central=P6_SHA) or
                not scene_previous["synthetic_self_test_pass"] or
                morphology_receipt["git_commit"]!="e3708f34cab6cc5fffe539287fca5bcde4da4e5a" or
                morphology_receipt["n_morphology_records"]!=432 or not morphology_receipt["morphology_self_test_pass"] or
                any(q["git_dirty"] or q["science_adopted"] or q["covariance_calibrated"] or not q["originals_unchanged"] or
                    tuple(q["target"])!=TARGET or (q["release"],q["region"])!=(RELEASE,REGION)
                    for q in (scene_previous,morphology_receipt)) or
                any(morphology_receipt["parent_sha256"][k]!=v for k,v in dict(hashes,target=P4_SHA,injection=P5_SHA).items())):
            raise ValueError("Unexpected SCENE-06e lineage")
    if sky_run:
        if sha(a.target_scene_report)!=TARGET_SCENE_SHA:
            raise ValueError("Frozen SCENE-06e differs")
        sky_previous=read(a.target_scene_report,"joint-scene.json")
        if (sky_previous["git_commit"]!="caeac9fab1f74813d91acd4d21f621094048384c" or
                sky_previous["git_dirty"] or not sky_previous["originals_unchanged"] or
                not sky_previous["baseline_replay_pass"] or not sky_previous["scene06e_self_test_pass"] or
                sky_previous["science_adopted"] or sky_previous["covariance_calibrated"] or
                sky_previous["n_target_fits"]!=60 or sky_previous["n_core_holdout_attempts"]!=40 or
                sky_previous["parent_sha256"]!=dict(hashes,target=P4_SHA,injection=P5_SHA,central=P6_SHA,
                    joint_scene=STRESS_PARENT_SHA,scene_morphology=SCENE_MORPHOLOGY_SHA)):
            raise ValueError("Unexpected SKY-07a lineage")
    if geom_run:
        if sha(a.joint_sky_report)!=JOINT_SKY_PARENT_SHA or sha(a.sky_recovery_report)!=SKY_RECOVERY_PARENT_SHA:
            raise ValueError("Frozen GEOM-08a parents differ")
        geom_previous=read(a.joint_sky_report,"joint-scene.json")
        recovery=read(a.sky_recovery_report,"robust-scale.json")
        if (geom_previous["git_commit"]!="f0133d647a4668eea061ba090aff5465e2fa486f" or
                geom_previous["parent_sha256"]!=dict(sky_previous["parent_sha256"],target_scene=TARGET_SCENE_SHA) or
                not geom_previous["sky07_self_test_pass"] or not geom_previous["sky07_external_replay_pass"] or
                geom_previous["n_sky07_attempts"]!=40 or
                recovery["git_commit"]!="a5f83ef46556267c6eac37adca33d6662170b21f" or
                recovery["parent_sha256"]["joint_sky"]!=JOINT_SKY_PARENT_SHA or
                not recovery["sky_recovery_self_test_pass"] or recovery["n_sky_recovery_attempts"]!=288 or
                any(q["git_dirty"] or q["science_adopted"] or q["covariance_calibrated"] or not q["originals_unchanged"] or
                    tuple(q["target"])!=TARGET or (q["release"],q["region"])!=(RELEASE,REGION) for q in (geom_previous,recovery))):
            raise ValueError("Unexpected GEOM-08a lineage")
    if joint_geom:
        if sha(a.free_geometry_report)!=GEOM08A_SHA or sha(a.geometry_recovery_report)!=GEOM08B_SHA:
            raise ValueError("Frozen GEOM-08c parents differ")
        free_geometry=read(a.free_geometry_report,"joint-scene.json")
        geom_recovery=read(a.geometry_recovery_report,"robust-scale.json")
        if (free_geometry["git_commit"]!="a6e393f8e6634cc40e27e454d25e3b9df2dc3958" or
                free_geometry["parent_sha256"]!=dict(geom_previous["parent_sha256"],joint_sky=JOINT_SKY_PARENT_SHA,sky_recovery=SKY_RECOVERY_PARENT_SHA) or
                free_geometry["n_geom08_attempts"]!=16 or not free_geometry["geom08_self_test_pass"] or not free_geometry["geom08_baseline_response_pass"] or
                geom_recovery["git_commit"]!="e2fbf2824b657c9da18f78325210d4097f1b01a9" or
                geom_recovery["parent_sha256"]!=dict(recovery["parent_sha256"],sky_recovery=SKY_RECOVERY_PARENT_SHA,free_geometry=GEOM08A_SHA) or
                geom_recovery["n_geom_recovery_attempts"]!=144 or not geom_recovery["geom_recovery_self_test_pass"] or
                any(q["git_dirty"] or q["science_adopted"] or q["covariance_calibrated"] or not q["originals_unchanged"] for q in (free_geometry,geom_recovery))):
            raise ValueError("Unexpected GEOM-08c lineage")
    if structure_run:
        if sha(a.joint_geometry_report)!=GEOM08C_SHA:
            raise ValueError("Frozen GEOM-08c differs")
        structure_previous=read(a.joint_geometry_report,"joint-scene.json")
        if (structure_previous["git_commit"]!="1354a400567adad4b21f10b39fa0779cd8b54eaf" or
                structure_previous["parent_sha256"]!=dict(free_geometry["parent_sha256"],free_geometry=GEOM08A_SHA,geometry_recovery=GEOM08B_SHA) or
                structure_previous["git_dirty"] or not structure_previous["originals_unchanged"] or
                structure_previous["science_adopted"] or structure_previous["geometry_adopted"] or structure_previous["covariance_calibrated"] or
                not structure_previous["geom08c_self_test_pass"] or not structure_previous["geom08c_response_replay_pass"] or
                structure_previous["n_geom08c_attempts"]!=16):
            raise ValueError("Unexpected STRUCT-09a lineage")
    if isophote_run:
        if sha(a.radial_model_report)!=STRUCT09A_SHA:
            raise ValueError("Frozen STRUCT-09a differs")
        isophote_previous=read(a.radial_model_report,"joint-scene.json")
        if (isophote_previous["git_commit"]!="b3768235ead219504b7f73e4e81029cdd79aba91" or
                isophote_previous["parent_sha256"]!=dict(structure_previous["parent_sha256"],joint_geometry=GEOM08C_SHA) or
                isophote_previous["git_dirty"] or not isophote_previous["originals_unchanged"] or
                isophote_previous["science_adopted"] or isophote_previous["geometry_adopted"] or isophote_previous["covariance_calibrated"] or
                not isophote_previous["structure09_self_test_pass"] or isophote_previous["n_structure09_attempts"]!=60):
            raise ValueError("Unexpected STRUCT-09b lineage")
    if flexible_run:
        if sha(a.isophote_report)!=STRUCT09B_SHA:
            raise ValueError("Frozen STRUCT-09b differs")
        flexible_previous=read(a.isophote_report,"joint-scene.json")
        if (flexible_previous["git_commit"]!="afd2e81103dfb52c9f335057776981aefb863569" or
                flexible_previous["parent_sha256"]!=dict(isophote_previous["parent_sha256"],radial_models=STRUCT09A_SHA) or
                flexible_previous["git_dirty"] or not flexible_previous["originals_unchanged"] or
                flexible_previous["science_adopted"] or flexible_previous["geometry_adopted"] or flexible_previous["covariance_calibrated"] or
                not flexible_previous["isophote09_self_test_pass"] or flexible_previous["n_isophote09_attempts"]!=50):
            raise ValueError("Unexpected STRUCT-09c lineage")
    if total_run:
        if sha(a.flexible_profile_report)!=FLEXIBLE09_SHA:
            raise ValueError("Frozen STRUCT-09c differs")
        total_previous=read(a.flexible_profile_report,"joint-scene.json")
        if (total_previous["git_commit"]!="8f805fdc2da2028ce1c05f00a7b8831b2b33ddb0" or
                total_previous["parent_sha256"]!=dict(flexible_previous["parent_sha256"],isophotes=STRUCT09B_SHA) or
                total_previous["git_dirty"] or not total_previous["originals_unchanged"] or
                total_previous["science_adopted"] or total_previous["geometry_adopted"] or total_previous["covariance_calibrated"] or
                not total_previous["flexible09_self_test_pass"] or total_previous["n_flexible09_attempts"]!=60):
            raise ValueError("Unexpected TOTAL-10a lineage")
    if covariance_run:
        if sha(a.native_aperture_report)!=TOTAL10A_SHA:
            raise ValueError("Frozen TOTAL-10a differs")
        aperture_previous=read(a.native_aperture_report,"joint-scene.json")
        if (aperture_previous["git_commit"]!="db5d38e0b34f3edfd9cf882db7dfff9ee82eb576" or
                aperture_previous["parent_sha256"]!=dict(total_previous["parent_sha256"],flexible_profiles=FLEXIBLE09_SHA) or
                aperture_previous["git_dirty"] or not aperture_previous["originals_unchanged"] or
                aperture_previous["science_adopted"] or aperture_previous["geometry_adopted"] or aperture_previous["covariance_calibrated"] or
                not aperture_previous["total10a_self_test_pass"] or aperture_previous["n_total10a_models"]!=14):
            raise ValueError("Unexpected TOTAL-10b lineage")
    if restoration_run:
        if sha(a.aperture_covariance_report)!=TOTAL10B_SHA:
            raise ValueError("Frozen TOTAL-10b differs")
        restoration_previous=read(a.aperture_covariance_report,"joint-scene.json")
        if (restoration_previous["git_commit"]!="c910fc0ae788ec8cf2e5b128c25328530899b326" or
                restoration_previous["parent_sha256"]!=dict(aperture_previous["parent_sha256"],native_apertures=TOTAL10A_SHA) or
                restoration_previous["git_dirty"] or not restoration_previous["originals_unchanged"] or
                restoration_previous["science_adopted"] or restoration_previous["geometry_adopted"] or restoration_previous["covariance_calibrated"] or
                not restoration_previous["total10b_self_test_pass"] or
                len(restoration_previous["total10b_fits"])!=2 or
                any(q["score_response"]["status"]!="CONDITIONAL_SCORE_RESPONSE" for q in restoration_previous["total10b_fits"].values())):
            raise ValueError("Unexpected TOTAL-10c lineage")
    if mask_recovery_run:
        if sha(a.mask_restoration_report)!=TOTAL10C_SHA:
            raise ValueError("Frozen TOTAL-10c differs")
        mask_previous=read(a.mask_restoration_report,"joint-scene.json")
        if (mask_previous["git_commit"]!="da0f482a2dd8d59261f5fc6694a8146c2771bc17" or
                mask_previous["parent_sha256"]!=dict(restoration_previous["parent_sha256"],aperture_covariance=TOTAL10B_SHA) or
                mask_previous["git_dirty"] or not mask_previous["originals_unchanged"] or
                mask_previous["science_adopted"] or mask_previous["geometry_adopted"] or mask_previous["covariance_calibrated"] or
                mask_previous["masked_flux_reconstructed"] or not mask_previous["total10c_self_test_pass"] or
                not mask_previous["total10c_aperture_replay_pass"] or mask_previous["n_total10c_models"]!=14):
            raise ValueError("Unexpected TOTAL-10d lineage")
    if restored_covariance_run:
        if sha(a.mask_recovery_report)!=TOTAL10D_SHA:
            raise ValueError("Frozen TOTAL-10d differs")
        recovery_previous=read(a.mask_recovery_report,"joint-scene.json")
        if (recovery_previous["git_commit"]!="ec27c45c5f15790eabff1a9df72c140539a0298d" or
                recovery_previous["parent_sha256"]!=dict(mask_previous["parent_sha256"],mask_restoration=TOTAL10C_SHA) or
                recovery_previous["git_dirty"] or not recovery_previous["originals_unchanged"] or
                recovery_previous["science_adopted"] or recovery_previous["geometry_adopted"] or
                recovery_previous["covariance_calibrated"] or recovery_previous["masked_flux_reconstructed"] or
                not recovery_previous["total10d_self_test_pass"] or recovery_previous["n_total10d_attempts"]!=48):
            raise ValueError("Unexpected TOTAL-10e lineage")
    if asymptotic_run:
        if sha(a.restored_covariance_report)!=TOTAL10E_SHA:
            raise ValueError("Frozen TOTAL-10e differs")
        asymptotic_previous=read(a.restored_covariance_report,"joint-scene.json")
        if (asymptotic_previous["git_commit"]!="40bd00404ebdb794dd3026186b38a60b5e0ddec5" or
                asymptotic_previous["parent_sha256"]!=dict(recovery_previous["parent_sha256"],mask_recovery=TOTAL10D_SHA) or
                asymptotic_previous["git_dirty"] or not asymptotic_previous["originals_unchanged"] or
                asymptotic_previous["science_adopted"] or asymptotic_previous["geometry_adopted"] or
                asymptotic_previous["covariance_calibrated"] or asymptotic_previous["masked_flux_reconstructed"] or
                not asymptotic_previous["total10e_self_test_pass"] or asymptotic_previous["n_total10e_cases"]!=18):
            raise ValueError("Unexpected TOTAL-10f lineage")
    x0,y0,x1,y1=ap["window_xyxy"];sl=np.s_[y0:y1,x0:x1]
    yy,xx=np.mgrid[y0:y1,x0:x1]
    images={}; ivars={}; validity={}; kernels={}; primary=None
    for b in BANDS:
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band=b)
        if frame.native_grid_fingerprint!=ap["native_grid"]: raise ValueError("Grid mismatch")
        for k,digest in frame.source_evidence["local_hashes"].items():
            rel=Path(frame.source_evidence["files"][k]).relative_to(root).as_posix()
            if entries[rel]["sha256"]!=digest: raise ValueError("Quartet hash mismatch")
        own=~frame.mask_reasons["NPRIMARY"][sl]
        if primary is None: primary=own.copy()
        elif not np.array_equal(primary,own): raise ValueError("Ownership mismatch between bands")
        if b=="g":
            w=frame.wcs; area=float(frame.local_pixel_area_arcsec2);scale=np.sqrt(area)
            ra,dec=w.all_pix2world(xx,yy,0);east,north=offsets(ra,dec)
        validity[b]=frame.valid[sl].copy()
        if b in FIT_BANDS:
            images[b]=frame.image_nMgy[sl].copy();ivars[b]=frame.invvar_nMgy2[sl].copy()
            with zipfile.ZipFile(a.moffat_report) as z: raw=z.read(b+"-kernel.npy")
            if ps["bands"][b]["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(raw).hexdigest()!=ps["bands"][b]["kernel_sha256"]:
                raise ValueError("Frozen core mismatch")
            kernels[b]=np.load(io.BytesIO(raw),allow_pickle=False)
        del frame
    common=np.logical_and.reduce([validity[b] for b in BANDS])
    if native_boolean_mask_sha256(common)!=ap["common_valid_sha256"]: raise ValueError("Common support replay")
    rows=sc["bands"]["g"]["near_or_large_sources"]
    px,py=w.all_world2pix(np.array([s["ra_deg"] for s in rows]),np.array([s["dec_deg"] for s in rows]),0)
    pos=np.column_stack((px-x0,py-y0))
    if not np.isfinite(pos).all(): raise ValueError("Nonfinite catalogue positions")
    sig=np.array([s["type"]=="PSF" and significant_astrometry(s) for s in rows],bool)
    ordinary=np.array([s["brick_primary"] and ident(s)!=TARGET_ID for s in rows],bool)
    if sum(ident(s)==TARGET_ID for s in rows)!=1: raise ValueError("Target candidate identity")
    sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.)) for s in rows])
    width=ap["reference_common_core_fwhm_arcsec"]
    union=circle_union(common.shape,pos[ordinary],np.minimum(30.,np.maximum(3*width,3*sizes[ordinary]))/scale)
    valid=common&~circle_union(common.shape,pos[sig],np.full(int(sig.sum()),3*width/scale))
    prior=next(t for t in ap["trials"] if t["center"]=="anchor" and t["mask"]=="gaia_significant")
    if native_boolean_mask_sha256(union)!=ap["partition_mask_sha256"] or native_boolean_mask_sha256(valid)!=prior["support_sha256"]:
        raise ValueError("P2.1 masks did not replay")
    selected=np.array([ident(s)==SOURCE_ID for s in rows],bool)
    if selected.sum()!=1: raise ValueError("Central candidate identity not unique")
    source=next(s for s in rows if ident(s)==SOURCE_ID)
    if source["type"]!="DEV" or not source["brick_primary"]: raise ValueError("Unexpected candidate type")
    if source!=p6["candidate_source"]:raise ValueError("P6 candidate differs")
    old=p4["profiles"]["reference"]["domains"]["75:native"]
    node=np.asarray(p4["profiles"]["reference"]["node"],float)
    rad,sector=ellipse(east,north,node);use=(rad<75.)&valid
    if native_boolean_mask_sha256(use)!=old["support_sha256"] or int(use.sum())!=old["observed_pixels"]:
        raise ValueError("P4 support differs")
    cx,cy=pos[selected][0]
    fine=np.hypot(xx-x0-cx,yy-y0-cy)*scale<12.
    keys,groups,counts=make_groups(use,fine,union,(x0,y0))
    core=keys[:,0]==0
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    response=[response_matrix(rad,nodes,groups,counts,kernels[b]) for b in FIT_BANDS]
    data=np.column_stack([group_mean(images[b],groups,counts) for b in FIT_BANDS])
    formal=np.column_stack([group_mean(np.divide(1.,ivars[b],out=np.zeros_like(ivars[b],dtype=float),where=ivars[b]>0),groups,counts)/counts for b in FIT_BANDS])
    if not np.isfinite(formal).all() or np.any(formal<=0):raise ValueError("Invalid group formal variance")
    np.testing.assert_allclose((data*counts[:,None]).sum(axis=0),old["observed_signed_flux_nMgy"]["zero"],rtol=1e-10,atol=1e-9)
    templates=compact_templates(use.shape,cx,cy,scale,float(source["shape_r_arcsec"]),kernels)
    block_templates={k:np.column_stack([group_mean(v,groups,counts) for v in vs]) for k,vs in templates.items()}
    models={"galaxy_only":None,**block_templates}
    start=np.asarray(old["estimators"]["P5.3"]["fits"]["constant_3fwhm_120"]["recovered_parameters"],float)
    for j,b in enumerate(FIT_BANDS):
        direct=fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*start[j])),kernels[b],mode="same")
        np.testing.assert_allclose(response[j]@sersic_intensity(nodes,*start[j]),group_mean(direct,groups,counts),rtol=1e-10,atol=1e-12)
    noise=np.asarray(p4["coherent_scale_hypothesis"],float)
    scales={"white_only":np.sqrt(formal),"coherent_floor":np.sqrt(formal+noise[None,:]**2)}
    skies={k:np.asarray(p4["skies_nMgy_pix"][k],float) for k in SKIES}
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,geometry_adopted=False,
        covariance_calibrated=False,masked_flux_reconstructed=False,z_status=p4["z_status"],
        target=TARGET,brick=BRICK,release=RELEASE,region=REGION,git_commit=git("rev-parse","HEAD"),git_dirty=False,
        parent_sha256=dict(hashes,target=P4_SHA,injection=P5_SHA,central=P6_SHA),
        support_sha256=native_boolean_mask_sha256(use),observed_pixels=int(use.sum()),candidate_source=source,candidate_match_confirmed=False,
        policy="Exact P4 native a75 support and fixed geometry/PSF. 4x4 native groups within candidate radius 12 arcsec; outer 64x64 catalogue strata. Each pixel once. Compact point uses bilinear impulse; extended circular Gaussian with catalogue radius as half-light radius hypothesis, not DEV profile. Fixed source position, independent nonnegative fluxes gr. Three fixed skies, white-only and coherent-floor conditional variance (no calibrated covariance). Robust joint soft-L1. No physical membership or production adoption.",
        group_keys=keys,counts=counts,formal_mean_variance=formal,raw_mean_nMgy_pix=data,compact_response=block_templates,
        n_core_groups=int(core.sum()),n_outer_groups=int((~core).sum()),n_core_pixels=int(counts[core].sum()),
        scales=scales,skies=skies,synthetic={},target_fits={})
    if asymptotic_run:
        out["parent_sha256"].update(asymptotic_previous["parent_sha256"],restored_covariance=TOTAL10E_SHA)
        run_total10f(out,asymptotic_previous,mask_previous,flexible_previous,groups,counts,area,east,north,rad,use,union,fine,kernels)
    elif restored_covariance_run:
        out["parent_sha256"].update(recovery_previous["parent_sha256"],mask_recovery=TOTAL10D_SHA)
        ra_j,dec_j=w.all_pix2world(np.array([cx-.5,cx+.5,cx,cx])+x0,
                                 np.array([cy,cy,cy-.5,cy+.5])+y0,0)
        e_j,n_j=offsets(ra_j,dec_j)
        jac=np.array([[e_j[1]-e_j[0],e_j[3]-e_j[2]],[n_j[1]-n_j[0],n_j[3]-n_j[2]]])
        run_total10e(out,recovery_previous,mask_previous,restoration_previous,flexible_previous,groups,counts,area,east,north,rad,
                     use,union,fine,images,ivars,kernels,source,(cx,cy),jac,noise)
    elif mask_recovery_run:
        out["parent_sha256"].update(mask_previous["parent_sha256"],mask_restoration=TOTAL10C_SHA)
        ra_j,dec_j=w.all_pix2world(np.array([cx-.5,cx+.5,cx,cx])+x0,
                                 np.array([cy,cy,cy-.5,cy+.5])+y0,0)
        e_j,n_j=offsets(ra_j,dec_j)
        jac=np.array([[e_j[1]-e_j[0],e_j[3]-e_j[2]],[n_j[1]-n_j[0],n_j[3]-n_j[2]]])
        run_mask_recovery(out,mask_previous,flexible_previous,sky_previous,groups,counts,core,area,east,north,rad,use,union,fine,
                          images,ivars,kernels,source,(cx,cy),jac,noise)
    elif restoration_run:
        out["parent_sha256"].update(restoration_previous["parent_sha256"],aperture_covariance=TOTAL10B_SHA)
        ra_j,dec_j=w.all_pix2world(np.array([cx-.5,cx+.5,cx,cx])+x0,
                                 np.array([cy,cy,cy-.5,cy+.5])+y0,0)
        e_j,n_j=offsets(ra_j,dec_j)
        jac=np.array([[e_j[1]-e_j[0],e_j[3]-e_j[2]],[n_j[1]-n_j[0],n_j[3]-n_j[2]]])
        run_total10a(out,total_previous,flexible_previous,sky_previous,groups,counts,core,node,area,east,north,rad,use,union,fine,
                     images,ivars,kernels,source,(cx,cy),jac,restore=True)
        for key in ("support_sha256","group_keys","counts","raw_mean_nMgy_pix","formal_mean_variance","compact_response","scales","skies"):
            np.testing.assert_equal(clean(out[key]),restoration_previous[key])
        for key in ("total10a_measurements","total10a_model_comparisons"):
            np.testing.assert_equal(clean(out[key]),aperture_previous[key])
        out["total10c_aperture_replay_pass"]=True
    elif covariance_run:
        out["parent_sha256"].update(aperture_previous["parent_sha256"],native_apertures=TOTAL10A_SHA)
        ra_j,dec_j=w.all_pix2world(np.array([cx-.5,cx+.5,cx,cx])+x0,
                                 np.array([cy,cy,cy-.5,cy+.5])+y0,0)
        e_j,n_j=offsets(ra_j,dec_j)
        jac=np.array([[e_j[1]-e_j[0],e_j[3]-e_j[2]],[n_j[1]-n_j[0],n_j[3]-n_j[2]]])
        run_total10b(out,aperture_previous,flexible_previous,sky_previous,root,sc,entries,groups,counts,core,node,area,east,north,rad,
                     use,union,fine,images,ivars,kernels,source,(cx,cy),jac,data,formal,scales,noise)
    elif total_run:
        out["parent_sha256"].update(total_previous["parent_sha256"],flexible_profiles=FLEXIBLE09_SHA)
        ra_j,dec_j=w.all_pix2world(np.array([cx-.5,cx+.5,cx,cx])+x0,
                                 np.array([cy,cy,cy-.5,cy+.5])+y0,0)
        e_j,n_j=offsets(ra_j,dec_j)
        jac=np.array([[e_j[1]-e_j[0],e_j[3]-e_j[2]],[n_j[1]-n_j[0],n_j[3]-n_j[2]]])
        run_total10a(out,total_previous,flexible_previous,sky_previous,groups,counts,core,node,area,east,north,rad,use,union,fine,
                     images,ivars,kernels,source,(cx,cy),jac)
    elif flexible_run:
        out["parent_sha256"].update(flexible_previous["parent_sha256"],isophotes=STRUCT09B_SHA)
        run_flexible09(out,flexible_previous,isophote_previous,sky_previous,root,sc,kernels,node,entries,groups,counts,core,
                       data,formal,scales,area,east,north,noise)
    elif isophote_run:
        out["parent_sha256"].update(isophote_previous["parent_sha256"],radial_models=STRUCT09A_SHA)
        run_isophote09(out,isophote_previous,structure_previous,sky_previous,root,sc,kernels,node,entries,groups,counts,core,
                       data,formal,scales,area,east,north,noise)
    elif structure_run:
        out["parent_sha256"].update(structure_previous["parent_sha256"],joint_geometry=GEOM08C_SHA)
        run_structure09(out,structure_previous,geom_previous,sky_previous,root,sc,kernels,node,entries,groups,counts,core,
                        data,formal,scales,area,east,north,noise)
    elif joint_geom:
        out["parent_sha256"].update(joint_scene=STRESS_PARENT_SHA,scene_morphology=SCENE_MORPHOLOGY_SHA,
                                   target_scene=TARGET_SCENE_SHA,joint_sky=JOINT_SKY_PARENT_SHA,sky_recovery=SKY_RECOVERY_PARENT_SHA,
                                   free_geometry=GEOM08A_SHA,geometry_recovery=GEOM08B_SHA)
        run_geom08c(out,geom_previous,free_geometry,sky_previous,root,sc,kernels,node,entries,groups,counts,core,nodes,response,
                    data,formal,scales,area,east,north,noise)
    elif geom_run:
        out["parent_sha256"].update(joint_scene=STRESS_PARENT_SHA,scene_morphology=SCENE_MORPHOLOGY_SHA,
                                   target_scene=TARGET_SCENE_SHA,joint_sky=JOINT_SKY_PARENT_SHA,sky_recovery=SKY_RECOVERY_PARENT_SHA)
        run_geom08(out,geom_previous,sky_previous,groups,counts,core,nodes,response,data,formal,scales,node,area,east,north,kernels)
    elif sky_run:
        out["parent_sha256"].update(joint_scene=STRESS_PARENT_SHA,scene_morphology=SCENE_MORPHOLOGY_SHA,target_scene=TARGET_SCENE_SHA)
        run_sky07(out,sky_previous,root,sc,kernels,node,entries,groups,counts,core,nodes,response,data,formal,scales,start,area,east,north,noise)
    elif morphology_run:
        out["parent_sha256"].update(joint_scene=STRESS_PARENT_SHA,scene_morphology=SCENE_MORPHOLOGY_SHA)
        # Actual local tangent Jacobian from symmetric native WCS offsets.
        ra_j,dec_j=w.all_pix2world(np.array([cx-.5,cx+.5,cx,cx])+x0,
                                 np.array([cy,cy,cy-.5,cy+.5])+y0,0)
        e_j,n_j=offsets(ra_j,dec_j)
        jac=np.array([[e_j[1]-e_j[0],e_j[3]-e_j[2]],[n_j[1]-n_j[0],n_j[3]-n_j[2]]])
        run_scene06e(out,scene_previous,source,groups,counts,core,nodes,response,models,data,formal,scales,skies,start,node,area,(cx,cy),jac,kernels)
    elif stress:
        out["parent_sha256"].update(joint_scene=STRESS_PARENT_SHA,finite_bridge=BRIDGE_SHA)
        run_psf_stress(out,previous,bridge,w,x0,y0,x1,y1,node,area,scale,cx,cy,source,groups,
                       counts,core,nodes,response,models,data,formal,scales,skies,start,kernels)
    else:
        # Same-family pure-signal closure plus mismatched compact templates. No real-background accuracy claim.
        truth_gal=np.column_stack([response[j]@sersic_intensity(nodes,*start[j]) for j in range(2)])
        truth_flux=np.array([2.,5.])
        for truth,tt in models.items():
            truth_data=truth_gal+(tt*truth_flux if tt is not None else 0.)
            case=out["synthetic"][truth]={}
            for name,template in models.items():
                for policy,sig in scales.items():
                    q=fit_scene(truth_data,sig,response,nodes,template,start,counts,core,node,area)
                    case[name+":"+policy]=q
                    if truth==name:
                        if q["status"]!="DIAGNOSTIC_NOT_ADOPTED":raise RuntimeError("Synthetic closure fit blocked")
                        np.testing.assert_allclose(q["parameters"],start,rtol=1e-5,atol=1e-8)
                        np.testing.assert_allclose(q["compact_flux_nMgy"],truth_flux if tt is not None else [0.,0.],rtol=1e-5,atol=1e-7)
            print("synthetic",truth,flush=True)
        out["synthetic_self_test_pass"]=True
        for name,template in models.items():
            for policy,sig in scales.items():
                for sky,off in skies.items():
                    q=fit_scene(data-off,sig,response,nodes,template,start,counts,core,node,area)
                    np.testing.assert_allclose(np.asarray(q["galaxy_support_nMgy"])+q["compact_support_nMgy"]+q["residual_signed_nMgy"],q["observed_support_nMgy"],rtol=1e-10,atol=1e-9)
                    out["target_fits"][name+":"+policy+":"+sky]=q
                    print(name,policy,sky,q["status"],flush=True)
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]:raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]:raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    prefix="total-10f-asymptotic-gls" if asymptotic_run else "total-10e-restored-covariance" if restored_covariance_run else "total-10d-mask-recovery" if mask_recovery_run else "total-10c-mask-restoration" if restoration_run else "total-10b-aperture-covariance" if covariance_run else "total-10a-native-apertures" if total_run else "struct-09c-flexible-profiles" if flexible_run else "struct-09b-nested-isophotes" if isophote_run else "struct-09a-radial-models" if structure_run else "geom-08c-joint-geometry-sky" if joint_geom else "geom-08a-free-geometry" if geom_run else "sky-07a-joint-background" if sky_run else "scene-06e-target-decomposition" if morphology_run else "core-03d-psf-stress" if stress else "benchmark-bk5n-joint-scene"
    dest=root/f"{prefix}-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("joint-scene.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0
if __name__=="__main__":
    import sys
    if "--ccd11-calibration-diagnostic" in sys.argv[1:]:
        raise SystemExit(ccd11b_main())
    raise SystemExit(ccd11_main() if "--ccd11-preflight" in sys.argv[1:] else main())
