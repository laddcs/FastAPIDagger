#Checks if the given th_prop is within the box defined by Dom 

def inbox(Dom, th_prop):
    for i in range(len(th_prop)):
        if not ((th_prop[i] >= Dom[i,0]).any() and (th_prop[i] <= Dom[i,1]).any()):
            return 0
    return 1