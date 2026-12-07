PROGRAM test_output_io
  ! The serial HDF5 sink of the split output (output_io_mod).
  !
  ! A time series is created, appended in two flushes and cut back as a
  ! restart does it; a frame written in the legacy Gkeyll layout is renamed
  ! into place and its time attribute read back. Everything is read with the
  ! HDF5 API so that the layout postgkyl relies on is checked too.
  USE prec_const, ONLY: dp
  USE hdf5
  USE output_io
  USE test_harness
  IMPLICIT NONE

  CHARACTER(len=*), PARAMETER :: SER = 'test_output_io_series.h5'
  CHARACTER(len=*), PARAMETER :: FRM = 'test_output_io_frame.h5'
  INTEGER, PARAMETER :: NC = 3
  INTEGER(HID_T) :: fid
  REAL(dp) :: t(5), cs(5), rows(NC,5), val
  INTEGER  :: jb(5), k, nkept
  LOGICAL  :: ok

  CALL start_suite('output_io')
  CALL io_delete(SER); CALL io_delete(FRM); CALL io_delete(FRM//'.part')

  !------------------------------------------------------------------ series
  CALL section('series: two flushes are appended in order')
  DO k = 1, 5
    t(k) = 0.5_dp*REAL(k-1,dp); cs(k) = REAL(10*(k-1),dp); jb(k) = k/4
    rows(:,k) = (/REAL(k,dp), REAL(10*k,dp), REAL(100*k,dp)/)
  ENDDO
  CALL io_series_create(SER, NC, fid)
  CALL io_attr(fid, '/', 'components', 'a,b,c')
  CALL io_series_append(fid, 3, t(1:3), cs(1:3), jb(1:3), rows(:,1:3))
  CALL io_close(fid)
  CALL io_open(SER, fid)
  CALL io_series_append(fid, 2, t(4:5), cs(4:5), jb(4:5), rows(:,4:5))
  CALL io_close(fid)
  CALL check_int('rows on disk', nrows(SER), 5)
  CALL check_real_arr('timeMesh', read_1d(SER, '/DataStruct/timeMesh', 5), t, 0._dp)
  CALL check_real_arr('data row 4 (C order: data[3,:])', read_row(SER, 4), rows(:,4), 0._dp)

  CALL section('series: a restart at t = 1 keeps t <= 1')
  CALL io_series_trim(SER, 1._dp + 1.e-9_dp, nkept)
  CALL check_int('rows kept', nkept, 3)
  CALL check_int('rows on disk', nrows(SER), 3)
  CALL io_open(SER, fid)
  CALL io_series_append(fid, 1, (/1.5_dp/), (/15._dp/), (/1/), RESHAPE((/7._dp,8._dp,9._dp/),(/NC,1/)))
  CALL io_close(fid)
  CALL check_int('rows after one more sample', nrows(SER), 4)
  CALL check_real_arr('last row', read_row(SER, 4), (/7._dp,8._dp,9._dp/), 0._dp)

  !------------------------------------------------------------------- frame
  CALL section('frame: written as .part, renamed into place')
  CALL io_create(FRM//'.part', fid)
  CALL io_group(fid, '/StructGrid')
  CALL io_attr(fid, '/StructGrid', 'vsLowerBounds', (/-0.5_dp, -1._dp/))
  CALL io_attr(fid, '/StructGrid', 'vsUpperBounds', (/ 1.5_dp,  1._dp/))
  CALL io_attr(fid, '/StructGrid', 'vsNumCells',    (/2, 4/))
  CALL io_write(fid, '/StructGridField', (/(REAL(k,dp), k=1,16)/), (/2, 4, 2/))
  CALL io_group(fid, '/timeData')
  CALL io_attr(fid, '/timeData', 'vsTime', 2.25_dp)
  CALL io_attr(fid, '/', 'time', 2.25_dp)
  CALL io_close(fid)
  CALL check('the frame is not visible before the rename', .NOT. io_exists(FRM))
  CALL io_rename(FRM//'.part', FRM)
  CALL check('renamed', io_exists(FRM) .AND. (.NOT. io_exists(FRM//'.part')))
  CALL io_read_attr_r(FRM, 'time', val, ok)
  CALL check('time attribute found', ok)
  CALL check_real('time attribute', REAL(val,KIND(1._dp)), 2.25_dp, 0._dp)
  CALL io_read_attr_r(FRM, 'nothing', val, ok)
  CALL check('a missing attribute is reported', .NOT. ok)

  CALL io_delete(SER); CALL io_delete(FRM)
  CALL finish_suite

CONTAINS

  INTEGER FUNCTION nrows(fname)
    CHARACTER(len=*), INTENT(IN) :: fname
    INTEGER(HID_T)   :: f, d, s
    INTEGER(HSIZE_T) :: dims(1), mx(1)
    INTEGER :: e
    CALL h5fopen_f(fname, H5F_ACC_RDONLY_F, f, e)
    CALL h5dopen_f(f, '/DataStruct/timeMesh', d, e)
    CALL h5dget_space_f(d, s, e)
    CALL h5sget_simple_extent_dims_f(s, dims, mx, e)
    nrows = INT(dims(1))
    CALL h5sclose_f(s, e); CALL h5dclose_f(d, e); CALL h5fclose_f(f, e)
  END FUNCTION nrows

  FUNCTION read_1d(fname, path, n) RESULT(x)
    CHARACTER(len=*), INTENT(IN) :: fname, path
    INTEGER,          INTENT(IN) :: n
    REAL(dp) :: x(n)
    INTEGER(HID_T)   :: f, d
    INTEGER(HSIZE_T) :: dims(1)
    INTEGER :: e
    dims = n
    CALL h5fopen_f(fname, H5F_ACC_RDONLY_F, f, e)
    CALL h5dopen_f(f, path, d, e)
    CALL h5dread_f(d, H5T_NATIVE_DOUBLE, x, dims, e)
    CALL h5dclose_f(d, e); CALL h5fclose_f(f, e)
  END FUNCTION read_1d

  ! row k of /DataStruct/data, i.e. data[k-1, :] as h5py shows it
  FUNCTION read_row(fname, k) RESULT(x)
    CHARACTER(len=*), INTENT(IN) :: fname
    INTEGER,          INTENT(IN) :: k
    REAL(dp) :: x(NC)
    REAL(dp), ALLOCATABLE :: all(:,:)
    INTEGER(HID_T)   :: f, d
    INTEGER(HSIZE_T) :: dims(2)
    INTEGER :: e, n
    n = nrows(fname)
    ALLOCATE(all(NC, n))
    dims = (/INT(NC,HSIZE_T), INT(n,HSIZE_T)/)
    CALL h5fopen_f(fname, H5F_ACC_RDONLY_F, f, e)
    CALL h5dopen_f(f, '/DataStruct/data', d, e)
    CALL h5dread_f(d, H5T_NATIVE_DOUBLE, all, dims, e)
    CALL h5dclose_f(d, e); CALL h5fclose_f(f, e)
    x = all(:, k)
  END FUNCTION read_row

END PROGRAM test_output_io
