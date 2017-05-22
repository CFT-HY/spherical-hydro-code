#!/usr/bin/env python
#
# animate-matplotlib.py
#
# David Weir 2012-2015
#
# quick and dirty animated plots using matplotlib
# not very pretty, but it works
#
import sys, os, time, string, array, pylab, textwrap


def main():

    similarity = False
    animation = False

    if not len(sys.argv) in [3,4,5,6,7,8]:
        sys.stderr.write(textwrap.dedent('''\
            Usage: %s <output> <step> [phi0] [xmin] [xmax] [vmax] [prefix]
            
            output: usually \'field.dat\'
              step: interval between records to extract
              phi0: optional, vev for phi (to scale; default 1.0)
                    (NB: 2.02 for 'weak', 4.06 for 'intermediate',
                     1.78 for 'dimensionless scaled')
              xmin: optional, minimum for scaled x-axis (default 0)
              xmax: optional, maximum for scaled x-axis (default 1)
              vmax: optional, maximum for fluid velocity (default 0.1)
            prefix: optional, prefix to where data and plot files are saved
                    by default an empty string

            Parses a binary file, consisting of records written by the
            1D spherical hydro code.

            Writes ASCII files containing the extracted data, for
            records at the specified intervals; also creates
            plots of phi and the fluid velocity. These can be turned into
            animations.

        ''' % sys.argv[0]))
        sys.exit(100)

    filename = sys.argv[1]

    increment = int(sys.argv[2])
    phi0 = 1.0
    xmin = 0.0
    xmax = 1.0
    vmax = 0.1
    prefix = ""

    try:
        if len(sys.argv) > 3:
            phi0 = float(sys.argv[3])
    
        if len(sys.argv) > 4:
            xmin = float(sys.argv[4])

        if len(sys.argv) > 5:
            xmax = float(sys.argv[5])

        if len(sys.argv) > 6:
            vmax = float(sys.argv[6])

        if len(sys.argv) > 7:
            prefix = sys.argv[7]

    except ValueError, e:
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
    #

    # Read and output length
    L_value = array.array('i')
    L_value.read(fh,1)
    L = L_value.tolist()[0]
    sys.stderr.write('L=%d\n' % L)

    integer_offset = fh.tell()

    # How big is a record?
    t_value = array.array('d')
    x_values = array.array('d')
    vel_values = array.array('d')
    phi_values = array.array('d')
    temp_values = array.array('d')

    try:
        t_value.read(fh, 1)
        x_values.read(fh, L)
        vel_values.read(fh, L)
        phi_values.read(fh, L)
        temp_values.read(fh, L)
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
            if not i or not (i % increment == 0):
                fh.seek(record_offset,1)
                i = i + 1
                continue


            t_value = array.array('d')
            x_values = array.array('d')
            vel_values = array.array('d')
            phi_values = array.array('d')
            temp_values = array.array('d')

            try:
                t_value.read(fh, 1)
                x_values.read(fh, L)
                vel_values.read(fh, L)
                phi_values.read(fh, L)
                temp_values.read(fh, L)
            except EOFError:
                sys.stderr.write('Run out of file trying to read ' +
                                 'record %d\n' % i)
                break

            t = t_value.tolist()[0]

            x = x_values.tolist()


            vel = vel_values.tolist()
            phi = phi_values.tolist()
            temp = temp_values.tolist()

            # pylab 2x1 figure
            fig = pylab.figure()
            gs = pylab.GridSpec(2,1,height_ratios=[1,2])
            ax1 = pylab.subplot(gs[0])

            # Put time in title
            pylab.title(('t=%.1f $T_\mathrm{c}^{-1}$' % t),fontsize=15)

            # phi/phi0 plot:
            ax1.plot([xcoord/t for xcoord in x],
                     [ycoord/phi0 for ycoord in phi])

            ax1.axis([xmin, xmax, 0, 1.1])
            ax1.set_ylabel('$\phi/\phi_0$',fontsize=15)

            pylab.setp(ax1.get_xticklabels(), visible=False)

            # vel plot:
            ax2 = pylab.subplot(gs[1], sharex=ax1)
            ax2.plot([xcoord/t for xcoord in x], vel)

            ax2.axis([xmin, xmax, 0, vmax])
            ax2.set_ylabel('$V$',fontsize=15)

            # common x axis
            ax2.set_xlabel('$R/t$',fontsize=15)

            # save plot
            fig.savefig(prefix+'plot.%05d.jpeg' % i)
            sys.stderr.write('Saved plot to: '+prefix+'plot.%05d.jpeg\n' % i)
            pylab.close()

            ofile = open(prefix+'data-extracted.%05d.txt' % i,'w')
            
            #write time in first line, then write lattice
            #x position, velocity and phi in each succesive line
            ofile.write('%g\n' %(t))
            for l in range(0, len(x)):
                ofile.write('%g %g %g %g\n' % (x[l], vel[l], phi[l], temp[l]))

            ofile.close()

            sys.stderr.write('Saved ASCII data to: '+prefix+'data-extracted.%05d.txt\n'
                             % i)
			
            i = i + 1
			
    except KeyboardInterrupt:
        sys.stderr.write('Giving up gracefully...\n')

if __name__ == '__main__':
    main()
