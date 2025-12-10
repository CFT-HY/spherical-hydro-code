#!/usr/bin/env python
# Simply extract field.dat files outputted by spherical-hydro-code.
#
import sys, os, time, string, array, pylab, textwrap
import numpy as np


def main():

    similarity = False
    animation = False

    if not len(sys.argv) in [3,4,5]:
        sys.stderr.write(textwrap.dedent('''\
            Usage: %s <output> <step> [prefix] [with_E]
            
            output: usually \'field.dat\'
              step: interval between records to extract
            prefix: optional, prefix to where data and plot files are saved
                    by default an empty string
            with_E: optional, bool informing that E parameter has been saved
                    into the output file (false by default).

            Parses a binary file, consisting of records written by the
            1D spherical hydro code.

            Writes ASCII files containing the extracted data, for
            records at the specified intervals.

        ''' % sys.argv[0]))
        sys.exit(100)

    filename = sys.argv[1]

    increment = int(sys.argv[2])
    with_E = False
    prefix = ""

    try:
        if len(sys.argv) > 3:
            prefix = sys.argv[3]
    
        if len(sys.argv) > 4:
            with_E = bool(sys.argv[4])



    except ValueError as e:
        sys.stderr.write('Error: %s\n' % str(e))
        sys.stderr.write('All optional parameters must be numbers!\n')
        sys.exit(1)

                
    fh = open(filename, mode='rb')

    # --- binary file format: ---
    #
    # Preamble: one integer giving length of 'lattice'
    # Each record:
    #  - one double giving the current (physical) time
    #  - an array of doubles giving coordinates of each site
    #  - an array of doubles giving the fluid velocity through the
    #    boundary of the current site (positive sense = radially out)
    #  - an array of doubles giving the scalar field value at the current site
    #  - an array of doubles giving the temperature at the current site
    #  - Possibly an array of doubles giving the energy E at the current site.
    #

    # Read and output length
    L_value = array.array('i')
    L_value.fromfile(fh,1)
    L = L_value.tolist()[0]
    sys.stderr.write('L=%d\n' % L)

    integer_offset = fh.tell()

    # How big is a record?
    t_value = array.array('d')
    x_values = array.array('d')
    vel_values = array.array('d')
    phi_values = array.array('d')
    temp_values = array.array('d')
    if with_E:
        E_values = array.array('d')

    try:
        t_value.fromfile(fh, 1)
        x_values.fromfile(fh, L)
        vel_values.fromfile(fh, L)
        phi_values.fromfile(fh, L)
        temp_values.fromfile(fh, L)
        if with_E:
            E_values.fromfile(fh, L)
    except EOFError:
        sys.stderr.write('Can\'t even read a single record!\n')
        sys.exit(100)


    # How long was that record? Clunky way of doing it, doesn't really matter.
    record_offset = fh.tell()-integer_offset
    fh.seek(integer_offset)


    sys.stderr.write('Record is %d bytes\n' % record_offset)
    sys.stderr.write('Going to extract every %d records\n' % increment)


    i = 0

    try:

        # We don't know how many records there are...
        while True:

            # Skip it, and also skip first record
            if not (i % increment == 0):
                fh.seek(record_offset,1)
                i = i + 1
                continue


            t_value = array.array('d')
            x_values = array.array('d')
            vel_values = array.array('d')
            phi_values = array.array('d')
            temp_values = array.array('d')

            if with_E:
                E_values = array.array('d')


            try:
                t_value.fromfile(fh, 1)
                x_values.fromfile(fh, L)
                vel_values.fromfile(fh, L)
                phi_values.fromfile(fh, L)
                temp_values.fromfile(fh, L)
                if with_E:
                    E_values.fromfile(fh, L)
            except EOFError:
                sys.stderr.write('Run out of file trying to read ' +
                                 'record %d\n' % i)
                break

            t = t_value.tolist()[0]

            x = np.array(x_values.tolist())

            vel = np.array(vel_values.tolist())
            phi = np.array(phi_values.tolist())
            temp = np.array(temp_values.tolist())
            if with_E:
                E = np.array(E_values.tolist())

            ofile_name = prefix + 'data-extracted.%05d.txt' % i
            ofile = open(ofile_name, 'w')
            
            # write time in first line, then write lattice
            # x position, velocity and phi in each successive line
            # ofile.write('%g\n' %(t))

            if with_E:
                ofile.write('x xi vel phi temp E\n')
            else:
                ofile.write('x xi vel phi temp\n')

            if abs(t) < 1e-6:
                sys.stderr.write('WARNING t=%g, which is too small: setting xi column to zero in output\n' % t)
                xi = 0*x
            else:  
                xi = x/t
            for l in range(0, len(x)):
                if with_E:
                    ofile.write('%g %g %g %g %g %g\n'
                                % (x[l], xi[l], vel[l], phi[l], temp[l], E[l]))
                else:
                    ofile.write('%g %g %g %g %g \n'
                                % (x[l], xi[l], vel[l], phi[l], temp[l]))
                
            ofile.close()

            sys.stderr.write('time t=%g: saved ASCII data to: %s\n'
                             % (t, ofile_name))
			
            i = i + 1
			
    except KeyboardInterrupt:
        sys.stderr.write('Giving up gracefully...\n')

if __name__ == '__main__':
    main()