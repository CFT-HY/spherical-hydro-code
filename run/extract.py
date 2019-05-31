#!/usr/bin/env python
# Simply extract field.dat files outputted by spherical-hydro-code.
#
import sys, os, time, string, array, pylab, textwrap


def main():

    similarity = False
    animation = False

    if not len(sys.argv) in [3,4,5,6]:
        sys.stderr.write(textwrap.dedent('''\
            Usage: %s <output> <step> [prefix] [with_E] [with_pi]
            
            output:  usually \'field.dat\'
              step:  interval between records to extract
            prefix:  optional, prefix to where data and plot files are saved
                     by default an empty string
            with_E:  optional, bool (0 false, 1 true) informing that E parameter 
                     has been saved into the output file (false by default).
            with_pi: optional, bool (0 false, 1 true) informing that pi parameter 
                     has been saved into the output file (false by default).

            Parses a binary file, consisting of records written by the
            1D spherical hydro code.

            Writes ASCII files containing the extracted data, for
            records at the specified intervals.

        ''' % sys.argv[0]))
        sys.exit(100)

    filename = sys.argv[1]

    increment = int(sys.argv[2])
    with_E = False
    with_pi = False
    prefix = ""

    try:
        if len(sys.argv) > 3:
            prefix = sys.argv[3]
    
        if len(sys.argv) > 4:
            with_E = bool(int(sys.argv[4]))
        if len(sys.argv) > 5:
            with_pi = bool(int(sys.argv[5]))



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
    #  - Possibly an array of doubles giving the conjugate momenta pi at the
    #    current site.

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
    if with_pi:
        pi_values = array.array('d')

    try:
        t_value.fromfile(fh, 1)
        x_values.fromfile(fh, L)
        vel_values.fromfile(fh, L)
        phi_values.fromfile(fh, L)
        temp_values.fromfile(fh, L)
        if with_E:
            E_values.fromfile(fh, L)
        if with_pi:
            pi_values.fromfile(fh, L)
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
            if with_pi:
                pi_values = array.array('d')


            try:
                t_value.fromfile(fh, 1)
                x_values.fromfile(fh, L)
                vel_values.fromfile(fh, L)
                phi_values.fromfile(fh, L)
                temp_values.fromfile(fh, L)
                if with_E:
                    E_values.fromfile(fh, L)
                if with_pi:
                    pi_values.fromfile(fh, L)

            except EOFError:
                sys.stderr.write('Run out of file trying to read ' +
                                 'record %d\n' % i)
                break

            t = t_value.tolist()[0]

            x = x_values.tolist()


            vel = vel_values.tolist()
            phi = phi_values.tolist()
            temp = temp_values.tolist()
            if with_E:
                E = E_values.tolist()
            if with_pi:
                pi = pi_values.tolist()

            ofile = open(prefix+'data-extracted.%05d.txt' % i,'w')
            
            # write time in first line, then write lattice
            # x position, velocity and phi in each successive line
            ofile.write('%g\n' %(t))
            for l in range(0, len(x)):
                if with_E and with_pi:
                    ofile.write('%g %g %g %g %g %g \n'
                                % (x[l], vel[l], phi[l], temp[l], E[l], pi[l]))
                elif with_E:
                    ofile.write('%g %g %g %g %g \n'
                                % (x[l], vel[l], phi[l], temp[l], E[l]))
                elif with_pi:
                    ofile.write('%g %g %g %g %g \n'
                                % (x[l], vel[l], phi[l], temp[l], pi[l]))                    
                else:
                    ofile.write('%g %g %g %g \n'
                                % (x[l], vel[l], phi[l], temp[l]))
                
            ofile.close()

            sys.stderr.write('Saved ASCII data to: '
                             + prefix
                             + 'data-extracted.%05d.txt\n'
                             % i)
			
            i = i + 1
			
    except KeyboardInterrupt:
        sys.stderr.write('Giving up gracefully...\n')

if __name__ == '__main__':
    main()
