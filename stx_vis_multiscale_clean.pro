;+
; Name: stx_vis_multiscale_clean
;
; Purpose: This function implements a multi-scale version of the CLEAN algorithm. It returns the multiscale-clean map in the case of
; STIX visibilities.
;
; Method: In this multi-scale approach, the solution is constructed as sum of sources of different size modeled by using a family
; of basis functions (playing the role of the clean beam) each one characterized by a specific scale (the support in the case of
; paraboloids basis functions and the FWHM in the case of Gaussian basis functions).
; This approach explicitly relies on the fact that STIX instrument samples the (u,v) plane according to circles
; characterized by increasing radii with the following implications:
;  1) the PSF is the sum of PSF components, each one associated to a specific circle (or groups of circles) of sampled visibilities
;  in the (u,v) plane.
;  2) the dirty map corresponding to the measured visibilities can be interpreted as the sum of several dirty maps, each one
;  corresponding to one PSF component.
;
; Choice of the scales: The choice of the scales is made by the user by grouping the circles in the (u,v) plane (i.e., by grouping
; the detectors). Once this choice has been done, the code automatically computes the corresponding PSF component and the FWHM of its
; central peak. Then it uses this value to build a basis function characterized by this scale value.
;
; In the STIX case (for example):
;
; grouping detectors   1 and 2   corresponds to  a scale of   7.1   arcsec
; grouping detectors   1, 2, 3   corresponds to  a scale of   7.1   arcsec
; grouping detectors   2, 3      corresponds to  a scale of   10.1  arcsec
; grouping detectors   2, 3, 4   corresponds to  a scale of   10.1  arcsec
; grouping detectors   3, 4      corresponds to  a scale of   14.5  arcsec
; grouping detectors   3, 4, 5   corresponds to  a scale of   14.5  arcsec
; grouping detectors   4, 5      corresponds to  a scale of   20.7  arcsec
; grouping detectors   4, 5, 6   corresponds to  a scale of   20.7  arcsec
; grouping detectors   5, 6      corresponds to  a scale of   29.6  arcsec
; grouping detectors   5, 6, 7   corresponds to  a scale of   29.6  arcsec
; grouping detectors   6, 7      corresponds to  a scale of   42.9  arcsec
; grouping detectors   6, 7, 8   corresponds to  a scale of   42.9  arcsec
; grouping detectors   7, 8      corresponds to  a scale of   59.9  arcsec
; grouping detectors   7, 8, 9   corresponds to  a scale of   59.9  arcsec
; grouping detectors   8, 9      corresponds to  a scale of   84.7  arcsec
; grouping detectors   8, 9, 10  corresponds to  a scale of   84.7  arcsec
; grouping detectors   9, 10     corresponds to  a scale of   119.6 arcsec
;
; Inputs:
;   - vis             visibility bag
;   - aux_data        structure containing the average values of SAS solution, apparent radius of the Sun, roll angle, pitch, yaw,
;                     L0 and B0 computed over a considered time range, to use for image reconstruction.
;
; Keyword inputs:
;   - image_dim       number of pixels in x and y, 1 or 2 element long vector or scalar
;                     images are square so the second number isn't used
;   - pixel_size      pixel size in asec (pixels are square)
;   - det_scale       10-element vector describing how the 30 detectors are grouped in a number of scales. Detectors with same
;                     resolution must have same scale and this is the reason why we need only 10-element vector to grouping scales. 
;                     The position in the array corresponds to the number of the label of the grid (i.e., for detectors 10a, 10b and 10c
;                     the number of the label is 10) in increasing order (i.e., 1, 2, 3,..., 10, from fine to coarse) while the entry 
;                     value corresponds to the assigned scale.  
;                     For instance, if 4 scales are used, the entries can assume the values:
;                     0  -->   the corresponding grids is not used
;                     1  -->   the corresponding grids is assigned to group/scale 1
;                     2  -->   the corresponding grids is assigned to group/scale 2
;                     3  -->   the corresponding grids is assigned to group/scale 3
;                     4  -->   the corresponding grids is assigned to group/scale 4
;                     ( i.e., [1,1,2,2,3,3,4,4,4,4] means detectors with labels 1a, 1b, 1c, 2a, 2b and 2c assigned to scale 1 
;                     (grids 1 and 2); detectors labelled with 3a, 3b, 3c, 4a, 4b and 4c assigned to scale 2 (grids 3 and 4); 
;                     detectors with labels 5a, 5b, 5c, 6a, 6b and 6c assigned to scale 3 (grids 5 and 6); finally, detectors
;                     labelled with 7a, 7b, 7c, 8a, 8b, 8c, 9a, 9b, 9c, 10a, 10b, and 10c assigned to scale 4 (grids 7,8,9 and 10) ). 
;                     See restrictions below.
;   - niter           max iterations  (default 100)
;   - gain            clean loop gain factor (default 0.05)
;   - gauss_basis     1b for gaussian basis-functions
;                     0b for parabolic basis-functions
;   - progress_map    1b to see the progress of the solution
;   - progress_iter   number of iterations after which the progress of the solution has to be updated (default 5)
;   - negative_max    if set, stop when the absolute maximum is a negative value (default 1)
;
; Restrictions:
;   - Scale values corresponding to not-used detectors must be = 0
;     (i.e., [0,1,2,2,3,3,4,4,4,4] means grid 1 is not used)
;   - Scale values must be in increasing order
;     (i.e., [1,1,3,3,2,2,4,4,4,4] is NOT allowed)
;   - Scale values must cover the whole range between 1 and the max value
;     (i.e., [1,1,2,2,2,2,4,4,4,4] is NOT allowed)


function stx_vis_multiscale_clean, vis, aux_data, image_dim = image_dim, pixel_size = pixel_size, $
  det_scale = det_scale, niter = niter, gain  = gain,gauss_basis = gauss_basis, progress_map = progress_map, $
  progress_iter = progress_iter, negative_max = negative_max, quiet=quiet

  det_scale_default = [1, 1, 2, 2, 3, 3, 4, 4, 5, 5]

  default, niter, 100
  default, image_dim, 129.
  image_dim0 = image_dim[0]
  default, pixel_size, 1.0
  default, negative_max, 1
  default, det_scale, det_scale_default
  default, gain, 0.1
  default, progress_map, 1
  default, progress_iter, 5
  default, gauss_basis, 0b
  default, quiet, 0
  
  ;;;;;;;;;;;;;;;;;; Number of STIX grids with different resolution
  ngrids = 10
    
  ;;;;;;;;;;;;;;;;;; Force the image_dim0 to be an odd number
  image_dim0 = floor( image_dim[0] ) / 2 * 2 +1

  ;;;;;;;;;;;;;;;;;; Number of scale
  nscale = max( det_scale )

  ;;;;;;;;;;;;;;;;;; Check 0: det_scale must be a vector of 10 elements
  if(n_elements(det_scale) ne ngrids) then begin
    message, 'Warning: det_scale must be a vector of 10 elements ==> Program halted here'
  endif
  
  ;;;;;;;;;;;;;;;;;; Check 1: scale values corresponding to not-used detectors must be = 0
  
  ;;;;;;;;;;;;;;;;;; Vector of detector indices
  stx_label=['10a','10b','10c','9a','9b','9c','8a','8b','8c','7a','7b','7c',$
             '6a','6b','6c','5a','5b','5c','4a','4b','4c','3a','3b','3c',$
             '2a','2b','2c','1a','1b','1c']
  det_ind= stx_label2ind(stx_label)+1

  ;;;;;;;;;;;;;;;;;; Input vector with 30 elements (each entry is replicate 3 times because STIX have triplets of detectors with
  ;;;;;;;;;;;;;;;;;; same resolution)
  j=0
  det_scale_30=intarr(3*ngrids)
  for i=0,ngrids-1 do begin
    det_scale_30(j:j+2:1)=det_scale(i)
    j=j+3
  endfor
  det_scale=det_scale_30
  
  not_present = where_arr(indgen(32)+1 ,get_uniq( vis.isc ), /notequal, not_present_count )
  ;;; detectors in position 8 and 9 are CFL and BKG respectively, so they are not included in the computation
  if( (not_present_count ge 1) and ( array_equal(not_present,[8,9]) eq 0 ) ) then begin
     det_scale[where_arr(reverse(det_ind),(not_present+1))]=0
  endif 
  
  ;;;;;;;;;;;;;;;;;; Detectors associated with non-zero scales
  det_scale_in = det_scale[where( det_scale )]
  
  ;;;;;;;;;;;;;;;;;; Check 2: scale values must be in increasing order
  dummy0 = where( det_scale_in-det_scale_in[sort( det_scale_in )],count)
  if count ne 0 then begin
    message, 'Warning: scales are not in increasing order ==> Program halted here' 
  endif

  ;;;;;;;;;;;;;;;;;; Check 3: scale values must cover the whole range between 1 and max value
  det_scale_in = det_scale[where( det_scale)]
  uniq_scale = get_uniq( det_scale_in )
  if ( max( uniq_scale ) ne n_elements( uniq_scale ) ) then begin
    print, 'Warning: scales must cover the whole range between 1 and max value ==> Non-zero scales re-arranged accordingly'
    k = 1
    i = 1
    while k ne n_elements( uniq_scale )+1 do begin
      ind_i = where( det_scale eq i, count )
      if count ne 0 then begin
        det_scale[ind_i] = k
        k = k+1
      endif
      i = i+1
    endwhile
    nscale = max( det_scale)
  endif
  
  ;;;;;;;;;;;;;;;;;
  if ~quiet then print,'Link detector/scale', det_scale(0:-1:3)
  if ~quiet then print,'Number of scales', nscale

  ;;;;;;;;;;;;;;;;;
  ;;;;;;; Computation of the basis functions as
  ;;;;;;; Gaussian (gauss_basis = 1) or as Parabolic functions (gauss_basis = 0)

  dirty_pixon_image_dim = image_dim0 * 2 + 1

  pixon = stx_vis_multiscale_pixon_gen( vis, npixel = dirty_pixon_image_dim[0], pixel_size = pixel_size, $
    psf = psf, dim_pixon = dim_pixon, detect = reverse(det_scale), $
    gauss_basis = gauss_basis, quiet = quiet )

  ;;;;;;; Computation of the cross-convolutions between basis-functions and
  ;;;;;;; PSFs at different scales

  image_dim = dim_pixon > image_dim0
  dirty_pixon_image_dim = image_dim * 2 + 1

  if image_dim0 ne image_dim then begin

    dirty_pixon_space = stx_vis_multiscale_psf_gen( vis, nscale, pixon, npixel = dirty_pixon_image_dim, $
      pixel_size = pixel_size, psf = psf, max_dirty_pixon = $
      max_dirty_pixon, init_psf = 1b, detect = reverse(det_scale) )
  endif else begin

    dirty_pixon_space = stx_vis_multiscale_psf_gen( vis, nscale, pixon, npixel = dirty_pixon_image_dim, $
      pixel_size = pixel_size, max_dirty_pixon = max_dirty_pixon, $
      init_psf = 0b, psf = psf, detect = reverse(det_scale) )
  endelse

  ;;;;;; Make the full dirty_map
  dirty_map_base = vis_bproj( vis, image_dim = image_dim, pixel_size = pixel_size, info = info);, _ref_extra = extra)
  nvis = n_elements(vis)

  ;;;;;; Make the dirty maps at each scale (taking into account that the backprojection algorithm
  ;;;;;; weights in different way each dirty map with respect to the number of visibilities available
  ;;;;;; at each scale)
  dirty_map_scale = reproduce( dirty_map_base, nscale )

  for i = 0, nscale-1 do begin
    ind = where( reverse(det_scale) eq i+1 )
    vis_dummy = vis[ind]
    countvis =n_elements(vis[ind].isc)

    dirty_map_scale[*, *, i] = vis_bproj( vis_dummy, image_dim = image_dim, pixel_size = pixel_size, info = info);, _ref_extra = extra )
    dirty_map_scale[*, *, i] = dirty_map_scale[*, *, i] * countvis / nvis
  endfor

  ;;;;;;;;;;; Scale-bias based on both the logarithmic sampling of the (u,v) plane
  ;;;;;;;;;;; and the max value in each dirty map. Scale-bias is used to enphasize
  ;;;;;;;;;;; small scales first.

  scl_bias = fltarr( nscale )
  ratio = 0.7

  dummy0=make_array(ngrids,1, /integer, /index, start=0,increment=1)
  scl_bias_0=reproduce(ratio^dummy0,3)
  scl_bias_0=scl_bias_0[sort(scl_bias_0)]
  scl_bias_0=reverse(scl_bias_0)
  
  for i = 0, nscale - 1  do begin
    ind = where( det_scale eq i+1 )
    scl_bias[i] = scl_bias_0[min( ind )]/max( dirty_map_scale[*,*,i] )
  end

  ;;;;;;;;;;; Check if there are scales where the dirty maps are just noise and set to zero
  ;;;;;;;;;;; the corresponding scale-bias values

  for i = 0, nscale-1 do begin
    minmax_val = minmax( dirty_map_scale[*,*,i] )
    if ( abs( minmax_val[0] ) GT minmax_val[1] ) then scl_bias[i] = 0
  endfor

  for i = 0, nscale-1 do if ~quiet then print,'Dirty map max, scale',i+1,', scaled by scale bias : ', max( dirty_map_scale[*, *, i] )*scl_bias[i]


  ;;;;;;;;;;; Enter the clean loop
  clean_component = replicate( {multi_clean_component, space_index: 0, flux: 0.0, location:0L}, niter )
  scale_mask = intarr( nscale ) + 1

  if progress_map then $
    if ~keyword_set( windows ) then begin
    window, 5
    windows = [!d.window, 0]
    window, 6
    windows[1] = !d.window
  endif

  for ii = 0, niter-1 do begin
    all_max = 0
    zscale = where( scale_mask, nzscale )

    if nzscale eq 0 then begin
      if ~quiet then print, 'Exit the clean loop'
      break
    endif

    ;;;; Find the overall (scaled) max
    for jz = 0, nzscale-1 do begin
      j = zscale[jz]
      amax = max( /absolute, dirty_map_scale[ *, *, j], jc )
      if negative_max and amax lt 0 then begin
        scale_mask[j] = 0
      endif
      this_max = abs(amax)*scl_bias[j]

      if this_max gt all_max then begin
        xypsf = jc
        all_max = this_max
        max_jscale = j
      endif

    endfor
    
    if ~quiet then print,'Max at scale: ', max_jscale+1

    ;;;;;;;; Divide the scaled max by the corresponding scale_bias factor
    ;;;;;;;; in order to use the true value in the updating rules
    all_max /= scl_bias[max_jscale]

    ;;;;;;;; Scale flux in pixon flux basis: max_dirty_pixon[max_jscale] is the
    ;;;;;;;; cross convolution between the basis-function at scale max_jscale and
    ;;;;;;;; the PSF at the same scale.
    ;;;;;;;; Get the fraction of the max_jscale,max_jscale component, multiply by
    ;;;;;;;; the gain and reserve
    flux = gain * all_max / max_dirty_pixon[max_jscale]
    clean_component[ii] = {multi_clean_component, max_jscale, flux, xypsf }

    ;;;;;;;; Update the dirty maps at each scale subtracting the cross convolution
    ;;;;;;;; between the basis function at scale max_jscale and the PSF at each scale
    for iscale = 0, nscale -1 do begin
      dummy = flux * vis_psf( vis, xypsf, psf00 = dirty_pixon_space[max_jscale].basis[iscale].map, $
        image_dim = image_dim, init = 0b)
      dirty_map_scale[ *, *, iscale] -= dummy
    endfor


    ;;;;;;;; Add the component (basis function at scale max_jscale) in the clean map.
    clean_map = exist( clean_map ) ? clean_map : fltarr( image_dim+lonarr(2) )
    clean_map = psf_add( xypsf, clean_map, flux * pixon[*,*, max_jscale] )

    ;;;;;;;; Progress map
    if progress_map and (ii mod progress_iter eq 0) then begin
      wset, windows[0]
      nrow = nscale / 2
      nrow = (2 * nrow) eq nscale ? nrow : nrow + 1
      !p.multi = [0, nrow, 2]
      for im = 0, nscale-1 do begin
        dirty_map_progress = make_map(dirty_map_scale[image_dim[0]/2-image_dim0/2:image_dim[0]/2+image_dim0/2, $
          image_dim[0]/2-image_dim0/2:image_dim[0]/2+image_dim0/2,im],$
          id = ' ', $
          xc = vis[0].xyoffset[0], yc = vis[0].xyoffset[1], $
          dx = pixel_size, dy = pixel_size, $
          xunits = 'arcsec', yunits = 'arcsec')
        string_tit='Dirty map at scale '+string(format='(i1.1)',im+1)
        plot_map, dirty_map_progress, title=string_tit
      endfor

      wset, windows[1]
      !p.multi = 0
      wait, .5
      clean_map_progress = make_map(clean_map[image_dim[0]/2-image_dim0/2:image_dim[0]/2+image_dim0/2, $
        image_dim[0]/2-image_dim0/2:image_dim[0]/2+image_dim0/2],$
        id = ' ', $
        xc = vis[0].xyoffset[0], yc = vis[0].xyoffset[1], $
        dx = pixel_size, dy = pixel_size, $
        xunits = 'arcsec', yunits = 'arcsec')
      plot_map, clean_map_progress, title='Clean Component map in progress', /limb, /cbar, fov = 4.

    endif

  endfor

  ;;;;;;;; Provide the clean map in the requested dimensions
  result = clean_map[image_dim[0]/2-image_dim0/2:image_dim[0]/2+image_dim0/2, $
    image_dim[0]/2-image_dim0/2:image_dim[0]/2+image_dim0/2]/pixel_size^2

  ;;;;;;;; Compute the residuals and add them to the clean map
  resid = dirty_map_scale[*,*,0]
  for iscale = 1, nscale -1 do resid = resid+dirty_map_scale[*,*,iscale]

  psftot = vis_psf( vis, image_dim = image_dim, pixel = pixel_size, init=1 )
  flux_psf = total( psftot ) * pixel_size * pixel_size


  residual = resid[image_dim[0]/2-image_dim0/2:image_dim[0]/2+image_dim0/2, $
    image_dim[0]/2-image_dim0/2:image_dim[0]/2+image_dim0/2] / flux_psf

  print, size(psftot), size(resid), size(residual)
  
  ;;;;;;;; Return clean map + residuals

  ;;;;;;;; Roll angle factor
  method     = 'Multiscale Clean'
  multiscale_map = stx_make_map(result+residual, aux_data, [pixel_size, pixel_size], method, vis)
  undefine, image_dim
  undefine, pixel_size
  return, multiscale_map

end