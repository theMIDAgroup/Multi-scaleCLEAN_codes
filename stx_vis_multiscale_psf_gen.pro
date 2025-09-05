;+
; Name: stx_vis_multiscale_psf_gen
;
; Purpose: This function computes the cross-convolutions between basis-functions and PSFs at
;          different scales (STIX)
;
; Inputs:
;   - vis - visibility bag
;   - nscale - number of different scale-function that compose the map
;   - pixon - basis functions
;
; Keyword inputs:
;   - npixel       number of pixels in x and y, 1 or 2 element long vector or scalar
;                  images are square so the second number isn't used
;   - pixel_size   pixel size in asec (pixels are square)
;   - detect       10-element vector containing for each grid the corresponding scale.
;                  ( i.e., [1,1,2,2,3,3,4,4,4,4] means detectors with labels 1a, 1b, 1c, 2a, 2b and 2c assigned to scale 1
;                  (grids 1 and 2); detectors labelled with 3a, 3b, 3c, 4a, 4b and 4c assigned to scale 2 (grids 3 and 4);
;                  detectors with labels 5a, 5b, 5c, 6a, 6b and 6c assigned to scale 3 (grids 5 and 6); finally, detectors
;                  labelled with 7a, 7b, 7c, 8a, 8b, 8c, 9a, 9b, 9c, 10a, 10b, and 10c assigned to scale 4 (grids 7,8,9 and 10) ).
;   - init_psf     1b to compute the psf
;                  0b to use the pre-computed psf
;
; Keyword outputs:
;   - psf             psf associated with each scale
;   - max_dirty_pixon vector containing the maximum values of the convolutions of basis functions and PSFs
;                     at the same scale (i.e., max_dirty_pixon[i]=max(convolve(psf[*,*,i], pixon[*,*,i]))

function stx_vis_multiscale_psf_gen, vis, nscale, pixon, npixel = npixel, pixel_size = pixel_size, psf = psf, $
                                     max_dirty_pixon = max_dirty_pixon, init_psf = init_psf, detect = detect

  default, init_psf, 1
  dim_psf = size(/dim, pixon[*,*,0])/2 * 2 +1
  default, npixel, dim_psf[0]
  default, pixel_size, 1.0
  default, detect, [1, 1, 2, 2, 3, 3, 4, 4, 5, 5]
 

  basis = replicate( { map:fltarr( npixel, npixel) }, nscale)
  space = replicate( {basis: basis}, nscale )
  max_dirty_pixon = fltarr( nscale )
  nvis = N_elements( vis )

  if init_psf then begin

    psf = fltarr( npixel, npixel, nscale )

    for ibasis = 0, nscale - 1  do begin

      ind = where( detect eq ibasis+1 )
      visin = vis[ind]
      countvis =n_elements(vis[ind].isc)

      dummy = vis_psf( visin, image_dim = [npixel, npixel], pixel = pixel_size, /init)
      psf[*,*,ibasis] = dummy*countvis/nvis

      for jspace = 0, nscale - 1 do begin
        space[jspace].basis[ibasis].map = convolve( psf[*,*,ibasis], pixon[*,*,jspace] )
      endfor

      max_dirty_pixon[ibasis] = max( space[ibasis].basis[ibasis].map )

    endfor

  endif else begin

    for ibasis = 0, nscale-1 do begin

      for jspace = 0, nscale - 1 do begin
        space[jspace].basis[ibasis].map = convolve( psf[*,*, ibasis], pixon[*,*,jspace] )
      endfor
      max_dirty_pixon[ibasis] = max( space[ibasis].basis[ibasis].map )

    endfor

  endelse

  return, space
end
