MODULE output_io
  !   Physics-agnostic HDF5 sink of the 'split' output style.
  !
  !   Every routine here is serial: it is called by rank 0 only and opens,
  !   writes and closes its own files (no MPI-IO, no futils file table). It
  !   knows nothing about the solver: it writes real buffers with given shapes,
  !   attributes, and the legacy Gkeyll HDF5 layout that postgkyl reads as is:
  !
  !     frame:  /StructGrid      (group, attrs vsLowerBounds/vsUpperBounds/vsNumCells)
  !             /StructGridField (C shape (*cells, ncomp))
  !             /timeData        (group, attrs vsTime, vsStep)
  !     series: /DataStruct/timeMesh (nt), /DataStruct/data (nt, ncomp),
  !             /DataStruct/cstep (nt), /DataStruct/jobnum (nt)
  !
  !   The HDF5 Fortran API reverses the dimensions: a Fortran array (a,b,c)
  !   is seen from C (h5py, PyTables) as (c,b,a).
  USE hdf5
  USE, INTRINSIC :: iso_c_binding
  USE prec_const, ONLY: dp
  IMPLICIT NONE
  PRIVATE

  INTEGER, PARAMETER :: SERIES_CHUNK = 256

  PUBLIC :: io_init, io_create, io_open, io_close, io_group, io_write, io_write_int, &
            io_attr, io_read_attr_r, io_series_create, io_series_append, io_series_trim, &
            io_rename, io_mkdir, io_exists, io_delete

  INTERFACE io_attr
    MODULE PROCEDURE attr_s, attr_r, attr_i, attr_rv, attr_iv
  END INTERFACE io_attr

  LOGICAL :: initialized = .FALSE.

  INTERFACE
    INTEGER(C_INT) FUNCTION c_rename(old, new) BIND(C, name='rename')
      IMPORT :: C_INT, C_CHAR
      CHARACTER(KIND=C_CHAR), DIMENSION(*), INTENT(IN) :: old, new
    END FUNCTION c_rename
  END INTERFACE

CONTAINS

  SUBROUTINE io_init
    INTEGER :: err
    IF (initialized) RETURN
    CALL h5open_f(err)
    initialized = .TRUE.
  END SUBROUTINE io_init

  !---------------------------------------------------------------- files
  SUBROUTINE io_create(fname, fid)
    CHARACTER(len=*), INTENT(IN)  :: fname
    INTEGER(HID_T),   INTENT(OUT) :: fid
    INTEGER :: err
    CALL io_init
    CALL h5fcreate_f(TRIM(fname), H5F_ACC_TRUNC_F, fid, err)
    CALL chk(err, 'create '//TRIM(fname))
  END SUBROUTINE io_create

  SUBROUTINE io_open(fname, fid, readonly)
    CHARACTER(len=*), INTENT(IN)  :: fname
    INTEGER(HID_T),   INTENT(OUT) :: fid
    LOGICAL, OPTIONAL, INTENT(IN) :: readonly
    INTEGER :: err, acc
    CALL io_init
    acc = H5F_ACC_RDWR_F
    IF (PRESENT(readonly)) THEN
      IF (readonly) acc = H5F_ACC_RDONLY_F
    ENDIF
    CALL h5fopen_f(TRIM(fname), acc, fid, err)
    CALL chk(err, 'open '//TRIM(fname))
  END SUBROUTINE io_open

  SUBROUTINE io_close(fid)
    INTEGER(HID_T), INTENT(IN) :: fid
    INTEGER :: err
    CALL h5fclose_f(fid, err)
  END SUBROUTINE io_close

  !> Create a group (and its parents) if it does not exist yet.
  SUBROUTINE io_group(fid, path)
    INTEGER(HID_T),   INTENT(IN) :: fid
    CHARACTER(len=*), INTENT(IN) :: path
    INTEGER(HID_T) :: gid
    INTEGER :: err, k
    LOGICAL :: there
    ! walk the path component by component
    k = 2
    DO WHILE (k .LE. LEN_TRIM(path))
      IF (path(k:k) .EQ. '/') THEN
        CALL make(path(1:k-1))
      ENDIF
      k = k + 1
    ENDDO
    CALL make(TRIM(path))
  CONTAINS
    SUBROUTINE make(p)
      CHARACTER(len=*), INTENT(IN) :: p
      CALL h5lexists_f(fid, p, there, err)
      IF (.NOT. there) THEN
        CALL h5gcreate_f(fid, p, gid, err)
        CALL chk(err, 'create group '//p)
        CALL h5gclose_f(gid, err)
      ENDIF
    END SUBROUTINE make
  END SUBROUTINE io_group

  !> Write a real dataset of shape dims (Fortran order) from a flat buffer.
  !! The file type is double, or single when single_prec is set.
  SUBROUTINE io_write(fid, path, buf, dims, single_prec)
    INTEGER(HID_T),   INTENT(IN) :: fid
    CHARACTER(len=*), INTENT(IN) :: path
    REAL(dp),         INTENT(IN) :: buf(:)
    INTEGER,          INTENT(IN) :: dims(:)
    LOGICAL, OPTIONAL, INTENT(IN) :: single_prec
    INTEGER(HID_T)   :: sp, did, ftype
    INTEGER(HSIZE_T) :: hd(SIZE(dims))
    INTEGER :: err
    CALL io_init
    hd    = INT(dims, HSIZE_T)
    ftype = H5T_NATIVE_DOUBLE
    IF (PRESENT(single_prec)) THEN
      IF (single_prec) ftype = H5T_NATIVE_REAL
    ENDIF
    CALL h5screate_simple_f(SIZE(dims), hd, sp, err)
    CALL h5dcreate_f(fid, TRIM(path), ftype, sp, did, err)
    CALL chk(err, 'create dataset '//TRIM(path))
    CALL h5dwrite_f(did, H5T_NATIVE_DOUBLE, buf, hd, err)
    CALL chk(err, 'write dataset '//TRIM(path))
    CALL h5dclose_f(did, err)
    CALL h5sclose_f(sp, err)
  END SUBROUTINE io_write

  SUBROUTINE io_write_int(fid, path, buf)
    INTEGER(HID_T),   INTENT(IN) :: fid
    CHARACTER(len=*), INTENT(IN) :: path
    INTEGER,          INTENT(IN) :: buf(:)
    INTEGER(HID_T)   :: sp, did
    INTEGER(HSIZE_T) :: hd(1)
    INTEGER :: err
    hd = INT(SIZE(buf), HSIZE_T)
    CALL h5screate_simple_f(1, hd, sp, err)
    CALL h5dcreate_f(fid, TRIM(path), H5T_NATIVE_INTEGER, sp, did, err)
    CALL h5dwrite_f(did, H5T_NATIVE_INTEGER, buf, hd, err)
    CALL chk(err, 'write dataset '//TRIM(path))
    CALL h5dclose_f(did, err)
    CALL h5sclose_f(sp, err)
  END SUBROUTINE io_write_int

  !------------------------------------------------------------ attributes
  ! loc is a file id (root group) or a group/dataset id; obj names the
  ! object inside it ('.' for loc itself). An existing attribute is replaced.
  SUBROUTINE open_obj(loc, obj, oid)
    INTEGER(HID_T),   INTENT(IN)  :: loc
    CHARACTER(len=*), INTENT(IN)  :: obj
    INTEGER(HID_T),   INTENT(OUT) :: oid
    INTEGER :: err
    CALL h5oopen_f(loc, TRIM(obj), oid, err)
    CALL chk(err, 'open object '//TRIM(obj))
  END SUBROUTINE open_obj

  SUBROUTINE new_attr(oid, name, atype, sp, aid)
    INTEGER(HID_T),   INTENT(IN)  :: oid, atype, sp
    CHARACTER(len=*), INTENT(IN)  :: name
    INTEGER(HID_T),   INTENT(OUT) :: aid
    LOGICAL :: there
    INTEGER :: err
    CALL h5aexists_f(oid, TRIM(name), there, err)
    IF (there) CALL h5adelete_f(oid, TRIM(name), err)
    CALL h5acreate_f(oid, TRIM(name), atype, sp, aid, err)
    CALL chk(err, 'create attribute '//TRIM(name))
  END SUBROUTINE new_attr

  SUBROUTINE attr_s(loc, obj, name, val)
    INTEGER(HID_T),   INTENT(IN) :: loc
    CHARACTER(len=*), INTENT(IN) :: obj, name, val
    INTEGER(HID_T)   :: oid, sp, aid, atype
    INTEGER(HSIZE_T) :: d1(1) = (/1/)
    INTEGER :: err, n
    n = MAX(LEN_TRIM(val),1)
    CALL open_obj(loc, obj, oid)
    CALL h5tcopy_f(H5T_NATIVE_CHARACTER, atype, err)
    CALL h5tset_size_f(atype, INT(n, SIZE_T), err)
    CALL h5screate_f(H5S_SCALAR_F, sp, err)
    CALL new_attr(oid, name, atype, sp, aid)
    CALL h5awrite_f(aid, atype, val(1:n), d1, err)
    CALL h5aclose_f(aid, err)
    CALL h5sclose_f(sp, err)
    CALL h5tclose_f(atype, err)
    CALL h5oclose_f(oid, err)
  END SUBROUTINE attr_s

  SUBROUTINE attr_r(loc, obj, name, val)
    INTEGER(HID_T),   INTENT(IN) :: loc
    CHARACTER(len=*), INTENT(IN) :: obj, name
    REAL(dp),         INTENT(IN) :: val
    INTEGER(HID_T)   :: oid, sp, aid
    INTEGER(HSIZE_T) :: d1(1) = (/1/)
    INTEGER :: err
    CALL open_obj(loc, obj, oid)
    CALL h5screate_f(H5S_SCALAR_F, sp, err)
    CALL new_attr(oid, name, H5T_NATIVE_DOUBLE, sp, aid)
    CALL h5awrite_f(aid, H5T_NATIVE_DOUBLE, val, d1, err)
    CALL h5aclose_f(aid, err)
    CALL h5sclose_f(sp, err)
    CALL h5oclose_f(oid, err)
  END SUBROUTINE attr_r

  SUBROUTINE attr_i(loc, obj, name, val)
    INTEGER(HID_T),   INTENT(IN) :: loc
    CHARACTER(len=*), INTENT(IN) :: obj, name
    INTEGER,          INTENT(IN) :: val
    INTEGER(HID_T)   :: oid, sp, aid
    INTEGER(HSIZE_T) :: d1(1) = (/1/)
    INTEGER :: err
    CALL open_obj(loc, obj, oid)
    CALL h5screate_f(H5S_SCALAR_F, sp, err)
    CALL new_attr(oid, name, H5T_NATIVE_INTEGER, sp, aid)
    CALL h5awrite_f(aid, H5T_NATIVE_INTEGER, val, d1, err)
    CALL h5aclose_f(aid, err)
    CALL h5sclose_f(sp, err)
    CALL h5oclose_f(oid, err)
  END SUBROUTINE attr_i

  SUBROUTINE attr_rv(loc, obj, name, val)
    INTEGER(HID_T),   INTENT(IN) :: loc
    CHARACTER(len=*), INTENT(IN) :: obj, name
    REAL(dp),         INTENT(IN) :: val(:)
    INTEGER(HID_T)   :: oid, sp, aid
    INTEGER(HSIZE_T) :: d1(1)
    INTEGER :: err
    d1 = INT(SIZE(val), HSIZE_T)
    CALL open_obj(loc, obj, oid)
    CALL h5screate_simple_f(1, d1, sp, err)
    CALL new_attr(oid, name, H5T_NATIVE_DOUBLE, sp, aid)
    CALL h5awrite_f(aid, H5T_NATIVE_DOUBLE, val, d1, err)
    CALL h5aclose_f(aid, err)
    CALL h5sclose_f(sp, err)
    CALL h5oclose_f(oid, err)
  END SUBROUTINE attr_rv

  SUBROUTINE attr_iv(loc, obj, name, val)
    INTEGER(HID_T),   INTENT(IN) :: loc
    CHARACTER(len=*), INTENT(IN) :: obj, name
    INTEGER,          INTENT(IN) :: val(:)
    INTEGER(HID_T)   :: oid, sp, aid
    INTEGER(HSIZE_T) :: d1(1)
    INTEGER :: err
    d1 = INT(SIZE(val), HSIZE_T)
    CALL open_obj(loc, obj, oid)
    CALL h5screate_simple_f(1, d1, sp, err)
    CALL new_attr(oid, name, H5T_NATIVE_INTEGER, sp, aid)
    CALL h5awrite_f(aid, H5T_NATIVE_INTEGER, val, d1, err)
    CALL h5aclose_f(aid, err)
    CALL h5sclose_f(sp, err)
    CALL h5oclose_f(oid, err)
  END SUBROUTINE attr_iv

  !> Read a real scalar attribute of the root group of a file (ok = found).
  SUBROUTINE io_read_attr_r(fname, name, val, ok)
    CHARACTER(len=*), INTENT(IN)  :: fname, name
    REAL(dp),         INTENT(OUT) :: val
    LOGICAL,          INTENT(OUT) :: ok
    INTEGER(HID_T)   :: fid, aid
    INTEGER(HSIZE_T) :: d1(1) = (/1/)
    INTEGER :: err
    ok  = .FALSE.
    val = 0._dp
    IF (.NOT. io_exists(fname)) RETURN
    CALL io_init
    CALL h5fopen_f(TRIM(fname), H5F_ACC_RDONLY_F, fid, err)
    IF (err .LT. 0) RETURN
    CALL h5aexists_f(fid, TRIM(name), ok, err)
    IF (ok) THEN
      CALL h5aopen_f(fid, TRIM(name), aid, err)
      CALL h5aread_f(aid, H5T_NATIVE_DOUBLE, val, d1, err)
      CALL h5aclose_f(aid, err)
      ok = (err .GE. 0)
    ENDIF
    CALL h5fclose_f(fid, err)
  END SUBROUTINE io_read_attr_r

  !--------------------------------------------------------------- series
  !> Create an empty time series file in the legacy Gkeyll DataStruct layout.
  !! The real data are stored in single precision when single_prec is set.
  SUBROUTINE io_series_create(fname, ncomp, fid, single_prec)
    CHARACTER(len=*), INTENT(IN)  :: fname
    INTEGER,          INTENT(IN)  :: ncomp
    INTEGER(HID_T),   INTENT(OUT) :: fid
    LOGICAL, OPTIONAL, INTENT(IN) :: single_prec
    INTEGER(HID_T) :: ftype
    CALL io_init  ! the H5T_* constants are set by h5open_f
    ftype = H5T_NATIVE_DOUBLE
    IF (PRESENT(single_prec)) THEN
      IF (single_prec) ftype = H5T_NATIVE_REAL
    ENDIF
    CALL io_create(fname, fid)
    CALL io_group(fid, '/DataStruct')
    CALL unlimited(fid, '/DataStruct/timeMesh', 0, ftype)
    CALL unlimited(fid, '/DataStruct/data',     ncomp, ftype)
    CALL unlimited(fid, '/DataStruct/cstep',    0, ftype)
    CALL unlimited(fid, '/DataStruct/jobnum',   0, H5T_NATIVE_INTEGER)
  CONTAINS
    SUBROUTINE unlimited(fid, path, ncomp, dtype)
      INTEGER(HID_T),   INTENT(IN) :: fid, dtype
      CHARACTER(len=*), INTENT(IN) :: path
      INTEGER,          INTENT(IN) :: ncomp
      INTEGER(HID_T)   :: sp, did, plist
      INTEGER(HSIZE_T) :: d(2), mx(2), ch(2)
      INTEGER :: err, r
      IF (ncomp .GT. 0) THEN
        r = 2
        d  = (/INT(ncomp,HSIZE_T), 0_HSIZE_T/)
        mx = (/INT(ncomp,HSIZE_T), H5S_UNLIMITED_F/)
        ch = (/INT(ncomp,HSIZE_T), INT(SERIES_CHUNK,HSIZE_T)/)
      ELSE
        r = 1
        d  = (/0_HSIZE_T, 0_HSIZE_T/)
        mx = (/H5S_UNLIMITED_F, 0_HSIZE_T/)
        ch = (/INT(SERIES_CHUNK,HSIZE_T), 0_HSIZE_T/)
      ENDIF
      CALL h5screate_simple_f(r, d(1:r), sp, err, mx(1:r))
      CALL h5pcreate_f(H5P_DATASET_CREATE_F, plist, err)
      CALL h5pset_chunk_f(plist, r, ch(1:r), err)
      CALL h5dcreate_f(fid, path, dtype, sp, did, err, plist)
      CALL chk(err, 'create dataset '//path)
      CALL h5dclose_f(did, err)
      CALL h5pclose_f(plist, err)
      CALL h5sclose_f(sp, err)
    END SUBROUTINE unlimited
  END SUBROUTINE io_series_create

  !> Append nrow rows to an existing series file (opened by the caller).
  SUBROUTINE io_series_append(fid, nrow, t, cstep, jobnum, rows)
    INTEGER(HID_T), INTENT(IN) :: fid
    INTEGER,        INTENT(IN) :: nrow
    REAL(dp),       INTENT(IN) :: t(:), cstep(:), rows(:,:)
    INTEGER,        INTENT(IN) :: jobnum(:)
    IF (nrow .LE. 0) RETURN
    CALL extend_write_r(fid, '/DataStruct/timeMesh', 0, t(1:nrow))
    CALL extend_write_r(fid, '/DataStruct/cstep',    0, cstep(1:nrow))
    CALL extend_write_r(fid, '/DataStruct/data',     SIZE(rows,1), &
                        RESHAPE(rows(:,1:nrow), (/SIZE(rows,1)*nrow/)))
    CALL extend_write_i(fid, '/DataStruct/jobnum',   jobnum(1:nrow))
  CONTAINS
    SUBROUTINE extend_write_r(fid, path, ncomp, buf)
      INTEGER(HID_T),   INTENT(IN) :: fid
      CHARACTER(len=*), INTENT(IN) :: path
      INTEGER,          INTENT(IN) :: ncomp
      REAL(dp),         INTENT(IN) :: buf(:)
      INTEGER(HID_T)   :: did, fsp, msp
      INTEGER(HSIZE_T) :: off(2), cnt(2), newd(2)
      INTEGER :: err, r, n0
      CALL prepare(fid, path, ncomp, nrow, did, fsp, msp, off, cnt, newd, r, n0)
      CALL h5dwrite_f(did, H5T_NATIVE_DOUBLE, buf, cnt(1:r), err, msp, fsp)
      CALL chk(err, 'append to '//path)
      CALL h5sclose_f(msp, err); CALL h5sclose_f(fsp, err); CALL h5dclose_f(did, err)
    END SUBROUTINE extend_write_r
    SUBROUTINE extend_write_i(fid, path, buf)
      INTEGER(HID_T),   INTENT(IN) :: fid
      CHARACTER(len=*), INTENT(IN) :: path
      INTEGER,          INTENT(IN) :: buf(:)
      INTEGER(HID_T)   :: did, fsp, msp
      INTEGER(HSIZE_T) :: off(2), cnt(2), newd(2)
      INTEGER :: err, r, n0
      CALL prepare(fid, path, 0, nrow, did, fsp, msp, off, cnt, newd, r, n0)
      CALL h5dwrite_f(did, H5T_NATIVE_INTEGER, buf, cnt(1:r), err, msp, fsp)
      CALL chk(err, 'append to '//path)
      CALL h5sclose_f(msp, err); CALL h5sclose_f(fsp, err); CALL h5dclose_f(did, err)
    END SUBROUTINE extend_write_i
    SUBROUTINE prepare(fid, path, ncomp, nrow, did, fsp, msp, off, cnt, newd, r, n0)
      INTEGER(HID_T),   INTENT(IN)  :: fid
      CHARACTER(len=*), INTENT(IN)  :: path
      INTEGER,          INTENT(IN)  :: ncomp, nrow
      INTEGER(HID_T),   INTENT(OUT) :: did, fsp, msp
      INTEGER(HSIZE_T), INTENT(OUT) :: off(2), cnt(2), newd(2)
      INTEGER,          INTENT(OUT) :: r, n0
      INTEGER(HSIZE_T) :: d(2), mx(2)
      INTEGER :: err
      r = 1
      IF (ncomp .GT. 0) r = 2
      CALL h5dopen_f(fid, path, did, err)
      CALL chk(err, 'open dataset '//path)
      CALL h5dget_space_f(did, fsp, err)
      CALL h5sget_simple_extent_dims_f(fsp, d(1:r), mx(1:r), err)
      CALL h5sclose_f(fsp, err)
      n0 = INT(d(r))
      newd(1:r) = d(1:r)
      newd(r)   = d(r) + INT(nrow, HSIZE_T)
      CALL h5dset_extent_f(did, newd(1:r), err)
      CALL h5dget_space_f(did, fsp, err)
      off = 0; cnt(1:r) = newd(1:r)
      off(r) = INT(n0, HSIZE_T)
      cnt(r) = INT(nrow, HSIZE_T)
      CALL h5sselect_hyperslab_f(fsp, H5S_SELECT_SET_F, off(1:r), cnt(1:r), err)
      CALL h5screate_simple_f(r, cnt(1:r), msp, err)
    END SUBROUTINE prepare
  END SUBROUTINE io_series_append

  !> Cut a series file to the rows with time <= tmax. Returns the rows kept.
  SUBROUTINE io_series_trim(fname, tmax, nkept)
    CHARACTER(len=*), INTENT(IN)  :: fname
    REAL(dp),         INTENT(IN)  :: tmax
    INTEGER,          INTENT(OUT) :: nkept
    INTEGER(HID_T)   :: fid, did, sp
    INTEGER(HSIZE_T) :: d(2), mx(2)
    REAL(dp), ALLOCATABLE :: t(:)
    INTEGER :: err, n, k
    nkept = 0
    IF (.NOT. io_exists(fname)) RETURN
    CALL io_open(fname, fid)
    CALL h5dopen_f(fid, '/DataStruct/timeMesh', did, err)
    CALL h5dget_space_f(did, sp, err)
    CALL h5sget_simple_extent_dims_f(sp, d(1:1), mx(1:1), err)
    CALL h5sclose_f(sp, err)
    n = INT(d(1))
    ALLOCATE(t(MAX(n,1)))
    IF (n .GT. 0) CALL h5dread_f(did, H5T_NATIVE_DOUBLE, t(1:n), d(1:1), err)
    CALL h5dclose_f(did, err)
    nkept = 0
    DO k = 1, n
      IF (t(k) .LE. tmax) nkept = k
    ENDDO
    IF (nkept .LT. n) THEN
      CALL cut('/DataStruct/timeMesh', 1)
      CALL cut('/DataStruct/cstep',    1)
      CALL cut('/DataStruct/jobnum',   1)
      CALL cut('/DataStruct/data',     2)
    ENDIF
    CALL io_close(fid)
    DEALLOCATE(t)
  CONTAINS
    SUBROUTINE cut(path, r)
      CHARACTER(len=*), INTENT(IN) :: path
      INTEGER,          INTENT(IN) :: r
      INTEGER(HSIZE_T) :: dd(2), mm(2)
      INTEGER(HID_T)   :: dsid, ssp
      INTEGER :: e
      CALL h5dopen_f(fid, path, dsid, e)
      CALL h5dget_space_f(dsid, ssp, e)
      CALL h5sget_simple_extent_dims_f(ssp, dd(1:r), mm(1:r), e)
      CALL h5sclose_f(ssp, e)
      dd(r) = INT(nkept, HSIZE_T)
      CALL h5dset_extent_f(dsid, dd(1:r), e)
      CALL chk(e, 'trim '//path)
      CALL h5dclose_f(dsid, e)
    END SUBROUTINE cut
  END SUBROUTINE io_series_trim

  !----------------------------------------------------------- file system
  LOGICAL FUNCTION io_exists(fname)
    CHARACTER(len=*), INTENT(IN) :: fname
    INQUIRE(file=TRIM(fname), exist=io_exists)
  END FUNCTION io_exists

  SUBROUTINE io_rename(src, dst)
    CHARACTER(len=*), INTENT(IN) :: src, dst
    INTEGER(C_INT) :: ierr
    ierr = c_rename(TRIM(src)//C_NULL_CHAR, TRIM(dst)//C_NULL_CHAR)
    IF (ierr .NE. 0) WRITE(*,'(A)') ' >> output: could not rename '//TRIM(src)//' to '//TRIM(dst)
  END SUBROUTINE io_rename

  SUBROUTINE io_delete(fname)
    CHARACTER(len=*), INTENT(IN) :: fname
    INTEGER :: lu, ios
    IF (.NOT. io_exists(fname)) RETURN
    OPEN(newunit=lu, file=TRIM(fname), iostat=ios)
    IF (ios .EQ. 0) CLOSE(lu, status='delete')
  END SUBROUTINE io_delete

  SUBROUTINE io_mkdir(dir)
    CHARACTER(len=*), INTENT(IN) :: dir
    INTEGER :: stat, cstat
    IF (LEN_TRIM(dir) .EQ. 0) RETURN
    IF (TRIM(dir) .EQ. '.') RETURN
    CALL EXECUTE_COMMAND_LINE('mkdir -p "'//TRIM(dir)//'"', exitstat=stat, cmdstat=cstat)
    IF ((stat .NE. 0) .OR. (cstat .NE. 0)) &
      WRITE(*,'(A)') ' >> output: could not create the directory '//TRIM(dir)
  END SUBROUTINE io_mkdir

  SUBROUTINE chk(err, what)
    INTEGER,          INTENT(IN) :: err
    CHARACTER(len=*), INTENT(IN) :: what
    IF (err .LT. 0) WRITE(*,'(A)') ' >> output (HDF5): failed to '//TRIM(what)
  END SUBROUTINE chk

END MODULE output_io
